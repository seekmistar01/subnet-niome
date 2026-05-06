# The MIT License (MIT)
# Copyright © 2023 Yuma Rao
# Copyright © 2025 Genomes.io

import hashlib
import os
import sys
import time
from pathlib import Path
from typing import Tuple

import bittensor as bt

from niome_subnet.base.miner import BaseMinerNeuron
from niome_subnet.genomics.reference_alignment_caller import ReferenceAlignmentCaller
from niome_subnet.protocol import GenomicsTaskSynapse

bt.logging.on()

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


class Miner(BaseMinerNeuron):
    """
    NIOME reference-based variant-calling miner.

    This implementation replaces the placeholder empty VCF logic with:
      FASTQ pair -> reference alignment -> bcftools variant calling -> VCF content.

    Environment variables:
      NIOME_REFERENCE_FASTA   path to chr7/reference FASTA; default: ./references/chr7.fa
      NIOME_WORK_DIR          temp/cache work dir; default: ./work/niome_reference_miner
      NIOME_THREADS           aligner/samtools threads; default: 4
      NIOME_COMMAND_TIMEOUT   per-command timeout seconds; default: 55
    """

    MAX_RETRIES = 3

    def __init__(self, config=None):
        super(Miner, self).__init__(config=config)
        reference_fasta = os.getenv("NIOME_REFERENCE_FASTA", str(PROJECT_ROOT / "references" / "chr7.fa"))
        work_dir = os.getenv("NIOME_WORK_DIR", str(PROJECT_ROOT / "work" / "niome_reference_miner"))
        threads = int(os.getenv("NIOME_THREADS", "4"))
        command_timeout = int(os.getenv("NIOME_COMMAND_TIMEOUT", "55"))

        self.variant_caller = ReferenceAlignmentCaller(
            ref_fasta=reference_fasta,
            work_dir=work_dir,
            threads=threads,
            command_timeout=command_timeout,
            keep_work=True,
        )
        bt.logging.info(
            f"Reference miner initialized: reference={reference_fasta}, work_dir={work_dir}, "
            f"threads={threads}, timeout={command_timeout}s"
        )

    async def forward(self, synapse: GenomicsTaskSynapse) -> GenomicsTaskSynapse:
        """Generate VCF content for the incoming genomics task."""
        start_time = time.time()
        try:
            task_data = synapse.task.model_dump()
            task_id = task_data.get("task_id", "unknown")
            expected = task_data.get("expected_variant_count", "unknown")
            region = (task_data.get("genome_context") or {}).get("region", "unknown")
            bt.logging.info(f"Processing NIOME task={task_id}, region={region}, expected={expected}")

            vcf_content = self.variant_caller.call(task_data)
            elapsed_time = time.time() - start_time
            variant_count = sum(1 for line in vcf_content.splitlines() if line and not line.startswith("#"))
            vcf_hash = hashlib.sha256(vcf_content.encode("utf-8")).hexdigest()

            synapse.vcf_content = vcf_content
            synapse.elapsed_time = elapsed_time
            synapse.answer_json = {
                "vcf_hash": vcf_hash,
                "vcf_length": len(vcf_content),
                "variant_count": variant_count,
                "expected_variant_count": expected,
                "region": region,
                "model_version": "reference_alignment_v1",
                "elapsed_time": elapsed_time,
                "timestamp": time.time(),
            }

            bt.logging.info(
                f"Generated VCF task={task_id}: variants={variant_count}/{expected}, "
                f"length={len(vcf_content)}, time={elapsed_time:.2f}s"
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
                "model_version": "reference_alignment_v1",
                "elapsed_time": elapsed_time,
                "timestamp": time.time(),
            }
        return synapse

    def _generate_signature(self, answer_str: str, confidence: float) -> str:
        data = f"{answer_str}:{confidence}:{time.time()}"
        return hashlib.sha256(data.encode()).hexdigest()

    async def blacklist(self, synapse: GenomicsTaskSynapse) -> Tuple[bool, str]:
        """
        Keep the repo's default validator-only safety behavior.
        Tighten this if you want to require validator permit or stake threshold.
        """
        if synapse.dendrite is None or synapse.dendrite.hotkey is None:
            return True, "Missing dendrite hotkey"

        hotkey = synapse.dendrite.hotkey
        if hotkey not in self.metagraph.hotkeys:
            bt.logging.trace(f"Blacklisting unrecognized hotkey {hotkey}")
            return True, "Unrecognized hotkey"

        uid = self.metagraph.hotkeys.index(hotkey)
        if not self.config.blacklist.allow_non_registered and hotkey not in self.metagraph.hotkeys:
            return True, "Hotkey not registered"

        if self.config.blacklist.force_validator_permit:
            if not self.metagraph.validator_permit[uid]:
                return True, "Non-validator hotkey"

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
            bt.logging.info("Miner running...", time.time())
            time.sleep(5)
