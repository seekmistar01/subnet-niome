# NIOME Reference-Based Alignment Miner Patch

This patch implements strategy 1: **reference-based alignment**.

## Files

```text
neurons/miner.py
niome_subnet/genomics/reference_alignment_caller.py
scripts/setup_reference_miner.sh
```

## Algorithm

```text
paired FASTQ URLs
  -> download/cache reads
  -> align reads to reference with bwa-mem2/bwa/minimap2
  -> sort/index BAM with samtools
  -> call variants with bcftools mpileup + bcftools call
  -> normalize/split variants with bcftools norm
  -> if fewer than expected_variant_count, add reference-based pileup mismatch candidates
  -> keep exactly expected_variant_count best-ranked records when possible
  -> return VCF text in synapse.vcf_content
```

## Setup on your VPS

From the root of `subnet-niome`:

```bash
# Copy the patch files into the repo root first.
# Then put your attached reference file somewhere on the VPS and run:
bash scripts/setup_reference_miner.sh "/path/to/ref (1).fa"

export NIOME_REFERENCE_FASTA="$PWD/references/chr7.fa"
export NIOME_WORK_DIR="$PWD/work/niome_reference_miner"
export NIOME_THREADS=4
export NIOME_COMMAND_TIMEOUT=55
```

Then run your miner normally, for example:

```bash
python neurons/miner.py \
  --netuid 55 \
  --subtensor.network finney \
  --wallet.name YOUR_WALLET \
  --wallet.hotkey YOUR_HOTKEY \
  --axon.ip 0.0.0.0 \
  --axon.port 8091 \
  --axon.external_ip YOUR_SERVER_IP \
  --axon.external_port YOUR_EXTERNAL_PORT \
  --blacklist.force_validator_permit \
  --logging.debug
```

## Important notes

1. The first run can be slow if the reference is not indexed. Run `setup_reference_miner.sh` before starting mining.
2. The validator task timeout is tight, so use `bwa-mem2` if possible. `minimap2` is only a fallback.
3. The code tries to return exactly `expected_variant_count` records. If the read data has too few detectable variants, it returns as many high-confidence candidates as it can find.
4. The attached FASTA header is `>chr7`, so it matches regions like `chr7:117487850-117589790`.
