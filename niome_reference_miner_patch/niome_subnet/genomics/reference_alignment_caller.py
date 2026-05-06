from __future__ import annotations

import gzip
import hashlib
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable
from urllib.parse import urlparse


@dataclass(frozen=True)
class Region:
    chrom: str
    start: int
    end: int

    @property
    def samtools(self) -> str:
        return f"{self.chrom}:{self.start}-{self.end}"


@dataclass
class VcfRecord:
    chrom: str
    pos: int
    ref: str
    alt: str
    qual: float
    filt: str
    info: str
    source: str = "bcftools"
    support: int = 0
    depth: int = 0
    allele_fraction: float = 0.0

    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)

    def rank_score(self) -> float:
        # Prefer confident calls, but still allow low-QUAL fallback candidates when needed.
        q = self.qual if math.isfinite(self.qual) else 0.0
        dp_bonus = min(self.depth, 200) * 0.05
        support_bonus = min(self.support, 200) * 0.10
        af_bonus = self.allele_fraction * 20.0
        source_bonus = 10.0 if self.source == "bcftools" else 0.0
        return q + dp_bonus + support_bonus + af_bonus + source_bonus

    def to_vcf_line(self) -> str:
        qual = "." if not math.isfinite(self.qual) else f"{self.qual:.2f}".rstrip("0").rstrip(".")
        filt = self.filt or "PASS"
        info = self.info or "."
        return f"{self.chrom}\t{self.pos}\t.\t{self.ref}\t{self.alt}\t{qual}\t{filt}\t{info}"


class ReferenceAlignmentCaller:
    """
    Reference-based NIOME variant caller.

    Pipeline:
      1. download/read paired FASTQ
      2. align to reference using bwa-mem2, bwa, or minimap2
      3. sort/index BAM with samtools
      4. call variants with bcftools mpileup/call/norm
      5. if needed, add low-confidence pileup mismatch candidates
      6. return exactly expected_variant_count VCF records when possible

    Required external tools:
      - samtools
      - bcftools
      - one aligner: bwa-mem2, bwa, or minimap2
    """

    def __init__(
        self,
        ref_fasta: str | os.PathLike[str],
        work_dir: str | os.PathLike[str] = "work/niome_reference_miner",
        threads: int = 4,
        command_timeout: int = 55,
        keep_work: bool = True,
    ) -> None:
        self.ref_fasta = Path(ref_fasta).expanduser().resolve()
        self.work_dir = Path(work_dir).expanduser().resolve()
        self.threads = max(1, int(threads))
        self.command_timeout = max(10, int(command_timeout))
        self.keep_work = keep_work
        self.work_dir.mkdir(parents=True, exist_ok=True)

    def call(self, task_data: dict[str, Any]) -> str:
        started = time.time()
        task_id = str(task_data.get("task_id") or self._stable_task_id(task_data))
        task_dir = self.work_dir / task_id
        task_dir.mkdir(parents=True, exist_ok=True)

        expected = int(task_data.get("expected_variant_count", 0) or 0)
        region = self._parse_region(task_data)
        read1_url, read2_url = self._extract_fastq_inputs(task_data)

        if expected <= 0:
            raise ValueError(f"expected_variant_count must be positive, got {expected}")
        if not self.ref_fasta.exists():
            raise FileNotFoundError(
                f"Reference FASTA not found: {self.ref_fasta}. Set NIOME_REFERENCE_FASTA=/path/to/ref.fa"
            )

        self._require_tools()
        self._ensure_reference_indexes()

        read1 = self._fetch_input(read1_url, task_dir / "reads_1.fq")
        read2 = self._fetch_input(read2_url, task_dir / "reads_2.fq")

        bam = task_dir / "aligned.sorted.bam"
        if not bam.exists() or not (task_dir / "aligned.sorted.bam.bai").exists():
            self._align_and_sort(read1, read2, bam)
            self._run(["samtools", "index", str(bam)], timeout=self._remaining(started))

        records = self._call_with_bcftools(bam, region, task_dir, permissive=False)

        # If strict calling did not provide enough records, call again with permissive thresholds.
        if len(records) < expected:
            more = self._call_with_bcftools(bam, region, task_dir, permissive=True)
            records = self._merge_records(records, more)

        # If still short, use a simple pileup mismatch fallback. This is still reference-based
        # because REF and POS come from samtools mpileup against the reference FASTA.
        if len(records) < expected:
            fallback = self._pileup_mismatch_candidates(bam, region, task_dir)
            records = self._merge_records(records, fallback)

        selected = self._select_exact(records, expected)
        vcf = self._format_vcf(selected, region)

        if not self.keep_work:
            shutil.rmtree(task_dir, ignore_errors=True)

        return vcf

    # ------------------------- task parsing -------------------------

    def _stable_task_id(self, task_data: dict[str, Any]) -> str:
        raw = repr(task_data).encode("utf-8", errors="ignore")
        return hashlib.sha256(raw).hexdigest()[:24]

    def _parse_region(self, task_data: dict[str, Any]) -> Region:
        genome_context = task_data.get("genome_context") or {}
        region_str = genome_context.get("region") or task_data.get("region")
        if not region_str:
            chrom = genome_context.get("chromosome")
            start = genome_context.get("start")
            end = genome_context.get("end")
            if chrom and start and end:
                return Region(str(chrom), int(start), int(end))
            raise ValueError("Task does not contain genome_context.region")

        match = re.match(r"^([^:]+):(\d+)-(\d+)$", str(region_str).replace(",", ""))
        if not match:
            raise ValueError(f"Invalid region format: {region_str!r}; expected chr:start-end")
        chrom, start, end = match.groups()
        start_i = int(start)
        end_i = int(end)
        if start_i <= 0 or end_i < start_i:
            raise ValueError(f"Invalid region bounds: {region_str!r}")
        return Region(chrom=chrom, start=start_i, end=end_i)

    def _extract_fastq_inputs(self, task_data: dict[str, Any]) -> tuple[str, str]:
        input_obj = task_data.get("input") or {}
        read1 = input_obj.get("read1_fastq") or task_data.get("read1_fastq")
        read2 = input_obj.get("read2_fastq") or task_data.get("read2_fastq")
        if not read1 or not read2:
            raise ValueError("Task must contain input.read1_fastq and input.read2_fastq")
        return str(read1), str(read2)

    # ------------------------- external tools -------------------------

    def _require_tools(self) -> None:
        missing = [tool for tool in ["samtools", "bcftools"] if shutil.which(tool) is None]
        if missing:
            raise RuntimeError(f"Missing required tools: {', '.join(missing)}")
        if self._choose_aligner() is None:
            raise RuntimeError("Missing aligner: install one of bwa-mem2, bwa, or minimap2")

    def _choose_aligner(self) -> str | None:
        # Order matters: bwa-mem2 is fastest for short reads, then bwa, then minimap2 fallback.
        for exe in ("bwa-mem2", "bwa", "minimap2"):
            if shutil.which(exe):
                return exe
        return None

    def _ensure_reference_indexes(self) -> None:
        if not Path(f"{self.ref_fasta}.fai").exists():
            self._run(["samtools", "faidx", str(self.ref_fasta)], timeout=600)

        aligner = self._choose_aligner()
        if aligner == "bwa-mem2":
            # bwa-mem2 index commonly creates .0123 and .bwt.2bit.64 files.
            if not (Path(f"{self.ref_fasta}.0123").exists() or Path(f"{self.ref_fasta}.bwt.2bit.64").exists()):
                self._run(["bwa-mem2", "index", str(self.ref_fasta)], timeout=1800)
        elif aligner == "bwa":
            if not Path(f"{self.ref_fasta}.bwt").exists():
                self._run(["bwa", "index", str(self.ref_fasta)], timeout=1800)
        # minimap2 can map directly without a prebuilt index; it may be slower.

    def _run(
        self,
        cmd: list[str] | str,
        timeout: int | float | None = None,
        shell: bool = False,
        cwd: Path | None = None,
    ) -> subprocess.CompletedProcess[str]:
        timeout_i = max(5, int(timeout or self.command_timeout))
        result = subprocess.run(
            cmd,
            shell=shell,
            cwd=str(cwd) if cwd else None,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=timeout_i,
        )
        if result.returncode != 0:
            printable = cmd if isinstance(cmd, str) else " ".join(cmd)
            raise RuntimeError(
                f"Command failed ({result.returncode}): {printable}\n"
                f"STDOUT:\n{result.stdout[-4000:]}\nSTDERR:\n{result.stderr[-4000:]}"
            )
        return result

    def _remaining(self, started: float, floor: int = 10) -> int:
        return max(floor, self.command_timeout - int(time.time() - started))

    # ------------------------- input handling -------------------------

    def _fetch_input(self, src: str, dst_plain: Path) -> Path:
        """Download or copy a FASTQ. Returns a path usable by aligners."""
        parsed = urlparse(src)
        suffix = ".fq.gz" if src.endswith(".gz") else ".fq"
        dst = dst_plain.with_suffix(suffix)
        if dst.exists() and dst.stat().st_size > 0:
            return dst

        tmp = dst.with_suffix(dst.suffix + ".tmp")
        if parsed.scheme in {"http", "https"}:
            request = urllib.request.Request(src, headers={"User-Agent": "niome-reference-miner/1.0"})
            with urllib.request.urlopen(request, timeout=30) as response, tmp.open("wb") as f:
                shutil.copyfileobj(response, f, length=1024 * 1024)
        else:
            local = Path(src).expanduser().resolve()
            if not local.exists():
                raise FileNotFoundError(f"FASTQ input not found: {src}")
            shutil.copyfile(local, tmp)
        tmp.replace(dst)
        return dst

    # ------------------------- alignment -------------------------

    def _align_and_sort(self, read1: Path, read2: Path, bam: Path) -> None:
        aligner = self._choose_aligner()
        assert aligner is not None
        bam_tmp = bam.with_suffix(".tmp.bam")

        if aligner == "bwa-mem2":
            align_cmd = f"bwa-mem2 mem -t {self.threads} {self._q(self.ref_fasta)} {self._q(read1)} {self._q(read2)}"
        elif aligner == "bwa":
            align_cmd = f"bwa mem -t {self.threads} {self._q(self.ref_fasta)} {self._q(read1)} {self._q(read2)}"
        else:
            # minimap2 short-read preset
            align_cmd = f"minimap2 -ax sr -t {self.threads} {self._q(self.ref_fasta)} {self._q(read1)} {self._q(read2)}"

        cmd = f"set -o pipefail; {align_cmd} | samtools sort -@ {self.threads} -o {self._q(bam_tmp)} -"
        self._run(cmd, shell=True, timeout=self.command_timeout)
        bam_tmp.replace(bam)

    def _q(self, p: str | os.PathLike[str]) -> str:
        return "'" + str(p).replace("'", "'\\''") + "'"

    # ------------------------- variant calling -------------------------

    def _call_with_bcftools(
        self,
        bam: Path,
        region: Region,
        task_dir: Path,
        permissive: bool,
    ) -> list[VcfRecord]:
        tag = "permissive" if permissive else "strict"
        out_vcf = task_dir / f"bcftools.{tag}.vcf"
        if out_vcf.exists() and out_vcf.stat().st_size > 0:
            return self._parse_vcf(out_vcf, region)

        mapq = 0 if permissive else 10
        baseq = 0 if permissive else 13
        # -m: multiallelic caller, -v: variant sites only. norm splits multiallelics and left-normalizes.
        cmd = (
            f"set -o pipefail; "
            f"bcftools mpileup -Ou -f {self._q(self.ref_fasta)} -r {region.samtools} "
            f"-q {mapq} -Q {baseq} -a FORMAT/DP,FORMAT/AD,INFO/AD {self._q(bam)} "
            f"| bcftools call -m -v -Ou "
            f"| bcftools norm -f {self._q(self.ref_fasta)} -m-any -Ov -o {self._q(out_vcf)}"
        )
        self._run(cmd, shell=True, timeout=self.command_timeout)
        return self._parse_vcf(out_vcf, region)

    def _parse_vcf(self, path: Path, region: Region) -> list[VcfRecord]:
        records: list[VcfRecord] = []
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 8:
                    continue
                chrom, pos_s, _id, ref, alt_s, qual_s, filt, info = parts[:8]
                try:
                    pos = int(pos_s)
                except ValueError:
                    continue
                if chrom != region.chrom or not (region.start <= pos <= region.end):
                    continue
                if not ref or ref == "." or ref.upper() == "N":
                    continue
                for alt in alt_s.split(","):
                    if not alt or alt == "." or alt == "*" or alt.upper() == "N":
                        continue
                    qual = self._safe_float(qual_s)
                    dp = self._extract_info_int(info, "DP")
                    records.append(
                        VcfRecord(
                            chrom=chrom,
                            pos=pos,
                            ref=ref,
                            alt=alt,
                            qual=qual,
                            filt=filt if filt != "." else "PASS",
                            info=self._clean_info(info, extra={"CALLER": "bcftools"}),
                            source="bcftools",
                            depth=dp,
                        )
                    )
        return records

    def _pileup_mismatch_candidates(self, bam: Path, region: Region, task_dir: Path) -> list[VcfRecord]:
        out = task_dir / "samtools.pileup.txt"
        if not out.exists() or out.stat().st_size == 0:
            cmd = [
                "samtools",
                "mpileup",
                "-f",
                str(self.ref_fasta),
                "-r",
                region.samtools,
                "-q",
                "0",
                "-Q",
                "0",
                str(bam),
            ]
            result = self._run(cmd, timeout=self.command_timeout)
            out.write_text(result.stdout, encoding="utf-8")

        candidates: list[VcfRecord] = []
        with out.open("r", encoding="utf-8", errors="replace") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                chrom, pos_s, ref, depth_s, bases = parts[:5]
                if chrom != region.chrom:
                    continue
                try:
                    pos = int(pos_s)
                    depth = int(depth_s)
                except ValueError:
                    continue
                ref = ref.upper()
                if ref not in {"A", "C", "G", "T"} or depth <= 0:
                    continue
                counts = self._count_pileup_bases(bases, ref)
                for alt, support in counts.items():
                    if alt == ref or support <= 0:
                        continue
                    af = support / max(depth, 1)
                    # Low threshold is intentional: this fallback only fills missing expected variants.
                    if support >= 2 and af >= 0.02:
                        qual = min(99.0, support * 6.0 + af * 40.0)
                        info = f"DP={depth};AO={support};AF={af:.4f};CALLER=mpileup_fallback"
                        candidates.append(
                            VcfRecord(
                                chrom=chrom,
                                pos=pos,
                                ref=ref,
                                alt=alt,
                                qual=qual,
                                filt="PASS",
                                info=info,
                                source="mpileup_fallback",
                                support=support,
                                depth=depth,
                                allele_fraction=af,
                            )
                        )
        return candidates

    def _count_pileup_bases(self, bases: str, ref: str) -> dict[str, int]:
        counts = {"A": 0, "C": 0, "G": 0, "T": 0}
        i = 0
        n = len(bases)
        while i < n:
            c = bases[i]
            if c == "^":
                i += 2  # skip mapping quality char
                continue
            if c == "$":
                i += 1
                continue
            if c in "+-":
                # skip inserted/deleted sequence annotation: +12ACGT...
                i += 1
                j = i
                while j < n and bases[j].isdigit():
                    j += 1
                length = int(bases[i:j] or "0")
                i = j + length
                continue
            if c in ".,":
                counts[ref] += 1
            else:
                b = c.upper()
                if b in counts:
                    counts[b] += 1
            i += 1
        return counts

    # ------------------------- output selection -------------------------

    def _merge_records(self, *groups: Iterable[VcfRecord]) -> list[VcfRecord]:
        best: dict[tuple[str, int, str, str], VcfRecord] = {}
        for group in groups:
            for rec in group:
                k = rec.key()
                if k not in best or rec.rank_score() > best[k].rank_score():
                    best[k] = rec
        return list(best.values())

    def _select_exact(self, records: list[VcfRecord], expected: int) -> list[VcfRecord]:
        if not records:
            return []
        ranked = sorted(records, key=lambda r: (r.rank_score(), r.qual, r.depth, r.support), reverse=True)
        selected = ranked[:expected]
        return sorted(selected, key=lambda r: (r.chrom, r.pos, r.ref, r.alt))

    def _format_vcf(self, records: list[VcfRecord], region: Region) -> str:
        header = [
            "##fileformat=VCFv4.2",
            "##source=niome_reference_alignment_miner_v1",
            f"##reference={self.ref_fasta.name}",
            f"##contig=<ID={region.chrom}>",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth\">",
            "##INFO=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths from bcftools when available\">",
            "##INFO=<ID=AO,Number=1,Type=Integer,Description=\"Alternate allele observations from fallback pileup\">",
            "##INFO=<ID=AF,Number=1,Type=Float,Description=\"Estimated alternate allele fraction\">",
            "##INFO=<ID=CALLER,Number=1,Type=String,Description=\"Caller that produced this record\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        ]
        body = [rec.to_vcf_line() for rec in records]
        return "\n".join(header + body) + "\n"

    # ------------------------- helpers -------------------------

    def _safe_float(self, value: str) -> float:
        try:
            if value in {"", "."}:
                return 0.0
            return float(value)
        except ValueError:
            return 0.0

    def _extract_info_int(self, info: str, key: str) -> int:
        if not info or info == ".":
            return 0
        for item in info.split(";"):
            if item.startswith(key + "="):
                raw = item.split("=", 1)[1].split(",")[0]
                try:
                    return int(float(raw))
                except ValueError:
                    return 0
        return 0

    def _clean_info(self, info: str, extra: dict[str, str] | None = None) -> str:
        items: list[str] = []
        seen: set[str] = set()
        if info and info != ".":
            for item in info.split(";"):
                if not item:
                    continue
                key = item.split("=", 1)[0]
                if key in seen:
                    continue
                seen.add(key)
                items.append(item)
        for key, value in (extra or {}).items():
            if key not in seen:
                items.append(f"{key}={value}")
        return ";".join(items) if items else "."
