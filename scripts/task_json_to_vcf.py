#!/usr/bin/env python3
"""
Offline NIOME task -> VCF using the same pipeline as the historical in-process miner.

Reads a task JSON (default: /root/subnet55/task.json), runs ReferenceAlignmentCaller,
writes <output_dir>/<task_id>.vcf.

Run from repo root with venv:
  PYTHONPATH="$(pwd)" ./venv/bin/python scripts/task_json_to_vcf.py

Environment (same as in-process caller):
  NIOME_REFERENCE_FASTA, NIOME_WORK_DIR, NIOME_THREADS, NIOME_COMMAND_TIMEOUT,
  NIOME_SHIFT_VCF_POSITIONS_TO_TASK_REGION
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from niome_subnet.genomics.reference_alignment_caller import ReferenceAlignmentCaller


def _resolve_ref(path_str: str) -> Path:
    p = Path(path_str).expanduser()
    if not p.is_absolute():
        p = REPO_ROOT / p
    return p.resolve()


def main() -> None:
    default_task = os.getenv("NIOME_TASK_JSON", "/root/subnet55/task.json")
    default_out = os.getenv("NIOME_PRECOMPUTED_VCF_DIR", "/root/subnet55/vcfs")

    parser = argparse.ArgumentParser(description="Generate VCF from task JSON (offline).")
    parser.add_argument("--task-file", type=Path, default=Path(default_task), help="Path to task JSON")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(default_out),
        help="Directory for <task_id>.vcf",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Exact output file path (overrides --output-dir naming)",
    )
    args = parser.parse_args()

    task_path = args.task_file.expanduser().resolve()
    if not task_path.is_file():
        raise SystemExit(f"Task file not found: {task_path}")

    task_data = json.loads(task_path.read_text(encoding="utf-8"))
    task_id = task_data.get("task_id")
    if not task_id or not isinstance(task_id, str):
        raise SystemExit("task.json must contain a string task_id")
    if "/" in task_id or "\\" in task_id or task_id in (".", ".."):
        raise SystemExit("refusing unsafe task_id for filesystem use")

    cli_ref = (os.getenv("NIOME_REFERENCE_FASTA") or "").strip()
    default_ref = REPO_ROOT / "references" / "chr7.fa"
    reference_fasta = str(_resolve_ref(cli_ref or str(default_ref)))

    work_dir = os.getenv("NIOME_WORK_DIR", str(REPO_ROOT / "work" / "niome_reference_miner"))
    threads = int(os.getenv("NIOME_THREADS", "4"))
    command_timeout = int(os.getenv("NIOME_COMMAND_TIMEOUT", "900"))

    caller = ReferenceAlignmentCaller(
        ref_fasta=reference_fasta,
        work_dir=work_dir,
        threads=threads,
        command_timeout=command_timeout,
        keep_work=True,
    )

    t0 = time.perf_counter()
    vcf_content = caller.call(task_data)
    elapsed = time.perf_counter() - t0

    if args.output is not None:
        out_path = args.output.expanduser().resolve()
    else:
        out_dir = args.output_dir.expanduser().resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / f"{task_id}.vcf"

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(vcf_content, encoding="utf-8")

    n_var = sum(1 for ln in vcf_content.splitlines() if ln and not ln.startswith("#"))
    print(f"Wrote {out_path} ({n_var} variant lines) in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
