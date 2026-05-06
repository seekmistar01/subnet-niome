#!/usr/bin/env bash
set -euo pipefail

# Usage examples:
#   bash scripts/setup_reference_miner.sh "/path/to/ref.fa"
#   bash scripts/setup_reference_miner.sh "/mnt/data/ref (1).fa"

REF_SRC="${1:-}"
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF_DIR="$PROJECT_ROOT/references"
REF_DST="$REF_DIR/chr7.fa"

if [[ -z "$REF_SRC" ]]; then
  echo "Usage: bash scripts/setup_reference_miner.sh /path/to/ref.fa"
  exit 1
fi

if [[ ! -f "$REF_SRC" ]]; then
  echo "Reference file not found: $REF_SRC"
  exit 1
fi

if ! command -v samtools >/dev/null 2>&1 || ! command -v bcftools >/dev/null 2>&1; then
  echo "Installing samtools/bcftools/minimap2/bwa if apt is available..."
  if command -v apt-get >/dev/null 2>&1; then
    sudo apt-get update
    sudo apt-get install -y samtools bcftools minimap2 bwa
  else
    echo "apt-get not found. Install samtools, bcftools, and one aligner manually."
    exit 1
  fi
fi

mkdir -p "$REF_DIR"
cp "$REF_SRC" "$REF_DST"

samtools faidx "$REF_DST"

if command -v bwa-mem2 >/dev/null 2>&1; then
  bwa-mem2 index "$REF_DST"
elif command -v bwa >/dev/null 2>&1; then
  bwa index "$REF_DST"
elif command -v minimap2 >/dev/null 2>&1; then
  echo "Using minimap2 fallback; no reference index required."
else
  echo "No aligner found. Install bwa-mem2, bwa, or minimap2."
  exit 1
fi

echo "Reference miner setup complete."
echo "Set: export NIOME_REFERENCE_FASTA=$REF_DST"
