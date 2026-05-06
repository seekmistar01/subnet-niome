# The MIT License (MIT)
# Copyright © 2023 Yuma Rao
# Copyright © 2025 Genomes.io
# Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
# documentation files (the "Software"), to deal in the Software without restriction, including without limitation
# the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software,
# and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
# The above copyright notice and this permission notice shall be included in all copies or substantial portions of
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO
# THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
# THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
# OF CONTRACT, TORT OR OTHERWISE, ARISING FROM OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
# DEALINGS IN THE SOFTWARE.

import hashlib
import os
import sys
import time
from pathlib import Path
from typing import Tuple

import bittensor as bt

from niome_subnet.base.miner import BaseMinerNeuron
from niome_subnet.protocol import GenomicsTaskSynapse

bt.logging.on()

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


class Miner(BaseMinerNeuron):
    """
    NIOME miner that serves precomputed VCFs (no alignment at request time).

    Workflow:
      1) Offline: run scripts/task_json_to_vcf.py (task from e.g. /root/subnet55/task.json)
         to write <precomputed_dir>/<task_id>.vcf
      2) Online: validator sends GenomicsTaskSynapse; miner loads that file by synapse.task.task_id
         and returns synapse.vcf_content.

    Precomputed directory (first non-empty wins):
      1) CLI --neuron.precomputed_vcf_dir
      2) NIOME_PRECOMPUTED_VCF_DIR
      3) /root/subnet55/vcfs
    """

    MAX_RETRIES = 3

    def _resolve_precomputed_vcf_dir(self) -> Path:
        cli = (getattr(self.config.neuron, "precomputed_vcf_dir", None) or "").strip()
        env = (os.getenv("NIOME_PRECOMPUTED_VCF_DIR") or "").strip()
        default = "/root/subnet55/vcfs"
        raw = cli or env or default
        p = Path(raw).expanduser()
        if not p.is_absolute():
            p = PROJECT_ROOT / p
        return p.resolve()

    def __init__(self, config=None):
        super(Miner, self).__init__(config=config)
        self.precomputed_vcf_dir = self._resolve_precomputed_vcf_dir()
        bt.logging.info(
            f"Precomputed-VCF miner: serving from {self.precomputed_vcf_dir} "
            f"(run scripts/task_json_to_vcf.py to generate files)"
        )

    @staticmethod
    def _safe_task_id(task_id: str) -> bool:
        if not task_id or not isinstance(task_id, str):
            return False
        if "/" in task_id or "\\" in task_id or task_id in (".", ".."):
            return False
        return True

    async def forward(self, synapse: GenomicsTaskSynapse) -> GenomicsTaskSynapse:
        """Attach precomputed VCF for synapse.task.task_id."""
        start_time = time.time()
        try:
            if synapse.task is None:
                raise ValueError("synapse.task is None")

            task_data = synapse.task.model_dump()
            task_id = task_data.get("task_id", "")
            if not self._safe_task_id(task_id):
                raise ValueError(f"invalid or missing task_id: {task_id!r}")

            expected = task_data.get("expected_variant_count", "unknown")
            region = (task_data.get("genome_context") or {}).get("region", "unknown")
            bt.logging.info(
                f"Serving precomputed VCF for task={task_id} region={region} expected={expected}"
            )

            vcf_path = self.precomputed_vcf_dir / f"{task_id}.vcf"
            if not vcf_path.is_file():
                raise FileNotFoundError(
                    f"No precomputed VCF at {vcf_path}. "
                    f"Run: PYTHONPATH=<repo> ./venv/bin/python scripts/task_json_to_vcf.py "
                    f"(see scripts/task_json_to_vcf.py --help)"
                )

            vcf_content = vcf_path.read_text(encoding="utf-8")
            elapsed_time = time.time() - start_time
            variant_count = sum(
                1 for line in vcf_content.splitlines() if line and not line.startswith("#")
            )
            vcf_hash = hashlib.sha256(vcf_content.encode("utf-8")).hexdigest()

            synapse.vcf_content = vcf_content
            synapse.elapsed_time = elapsed_time
            synapse.answer_json = {
                "vcf_hash": vcf_hash,
                "vcf_length": len(vcf_content),
                "variant_count": variant_count,
                "expected_variant_count": expected,
                "region": region,
                "model_version": "precomputed_vcf_v1",
                "precomputed_path": str(vcf_path),
                "elapsed_time": elapsed_time,
                "timestamp": time.time(),
            }

            bt.logging.info(
                f"Returned precomputed VCF task={task_id}: variants={variant_count}/{expected}, "
                f"read_time={elapsed_time:.4f}s"
            )
            bt.logging.debug(f"VCF preview:\n{vcf_content[:1000]}")

        except Exception as exc:
            elapsed_time = time.time() - start_time
            bt.logging.error(f"Forward error after {elapsed_time:.2f}s: {exc}")
            synapse.error = str(exc)
            synapse.elapsed_time = elapsed_time
            synapse.vcf_content = ""
            synapse.answer_json = {
                "error": str(exc),
                "model_version": "precomputed_vcf_v1",
                "elapsed_time": elapsed_time,
                "timestamp": time.time(),
            }
        return synapse

    def _generate_signature(self, answer_str: str, confidence: float) -> str:
        data = f"{answer_str}:{confidence}:{time.time()}"
        return hashlib.sha256(data.encode()).hexdigest()

    async def blacklist(self, synapse: GenomicsTaskSynapse) -> Tuple[bool, str]:
        if synapse.dendrite is None or synapse.dendrite.hotkey is None:
            bt.logging.warning("Received a request without a dendrite or hotkey.")
            return True, "Missing dendrite or hotkey"

        hotkey = synapse.dendrite.hotkey
        registered = hotkey in self.metagraph.hotkeys

        if not self.config.blacklist.allow_non_registered and not registered:
            bt.logging.trace(f"Blacklisting un-registered hotkey {hotkey}")
            return True, "Unrecognized hotkey"

        if self.config.blacklist.force_validator_permit:
            if not registered:
                bt.logging.warning(
                    "Blacklisting request: validator permit required but hotkey "
                    f"{hotkey} not in metagraph"
                )
                return True, "Unrecognized hotkey"
            uid = self.metagraph.hotkeys.index(hotkey)
            if not self.metagraph.validator_permit[uid]:
                bt.logging.warning(
                    f"Blacklisting a request from non-validator hotkey {hotkey}"
                )
                return True, "Non-validator hotkey"

        bt.logging.trace(f"Not blacklisting hotkey {hotkey}")
        return False, "Hotkey recognized"

    async def priority(self, synapse: GenomicsTaskSynapse) -> float:
        if synapse.dendrite is None or synapse.dendrite.hotkey is None:
            return 0.0
        hotkey = synapse.dendrite.hotkey
        if hotkey not in self.metagraph.hotkeys:
            return 0.0
        uid = self.metagraph.hotkeys.index(hotkey)
        return float(self.metagraph.S[uid])


if __name__ == "__main__":
    with Miner() as miner:
        while True:
            bt.logging.info(f"Miner running... {time.time()}")
            time.sleep(5)
