#!/usr/bin/env python3
"""
Step 4 — Alignment (BWA-MEM + Samtools + MarkDuplicates)
Produces GATK / Mutect2-ready BAM files
"""

import subprocess
import logging
import sys
from pathlib import Path
from config import READS_DIR, TRIM_DIR, ALIGN_DIR, REF_GENOME, THREADS_ALIGN, MEM_PER_THREAD, ALIGN_TMP_DIR

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")

ALIGN_TMP_DIR.mkdir(parents=True, exist_ok=True)


# ---------------- UTIL ----------------
def run_cmd(cmd, step):
    logging.info(f"[STEP] {step}")
    result = subprocess.run(cmd)
    if result.returncode != 0:
        logging.error(f"Command failed: {' '.join(cmd)}")
        sys.exit(1)


def bam_complete(bam: Path) -> bool:
    return bam.exists() and (bam.with_suffix(".bam.bai")).exists()


def check_bwa_index(ref: Path):
    """Ensure BWA index exists"""
    required = [".amb", ".ann", ".bwt", ".pac", ".sa"]
    if not all(Path(str(ref) + ext).exists() for ext in required):
        run_cmd(["bwa", "index", str(ref)], "Building BWA index")
    else:
        logging.info("BWA index present")


def select_fastq(sample: str):
    trimmed_r1 = TRIM_DIR / f"{sample}_1_paired.fastq"
    trimmed_r2 = TRIM_DIR / f"{sample}_2_paired.fastq"
    raw_r1 = READS_DIR / f"{sample}_1.fastq"
    raw_r2 = READS_DIR / f"{sample}_2.fastq"

    if trimmed_r1.exists() and trimmed_r2.exists():
        logging.info(f"{sample}: using TRIMMED reads")
        return trimmed_r1, trimmed_r2
    elif raw_r1.exists() and raw_r2.exists():
        logging.info(f"{sample}: using RAW reads")
        return raw_r1, raw_r2
    else:
        raise FileNotFoundError(f"No FASTQs found for {sample}")


# ---------------- ALIGNMENT ----------------
def align_reads(r1: Path, r2: Path, sample: str) -> Path:
    ALIGN_DIR.mkdir(parents=True, exist_ok=True)
    ALIGN_TMP_DIR.mkdir(parents=True, exist_ok=True)

    sorted_bam = ALIGN_DIR / f"{sample}.sorted.bam"
    dedup_bam = ALIGN_DIR / f"{sample}.dedup.bam"
    metrics = ALIGN_DIR / f"{sample}.dup_metrics.txt"
    temp_sam = ALIGN_TMP_DIR / f"{sample}.tmp.sam"

    if bam_complete(dedup_bam):
        logging.info(f"Final BAM exists — skipping {sample}")
        return dedup_bam

    if temp_sam.exists():
        temp_sam.unlink()

    # ---------- BWA-MEM ----------
    logging.info(f"[STEP] Aligning {sample}")
    bwa_cmd = [
        "bwa", "mem", "-t", str(THREADS_ALIGN),
        "-R", f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA",
        str(REF_GENOME), str(r1), str(r2)
    ]

    with temp_sam.open("w") as sam_out:
        result = subprocess.run(bwa_cmd, stdout=sam_out)
        if result.returncode != 0:
            raise RuntimeError("BWA failed")

    # ---------- SORT ----------
    run_cmd([
        "samtools", "sort",
        "-@", str(THREADS_ALIGN),
        "-m", MEM_PER_THREAD,
        "-o", str(sorted_bam),
        str(temp_sam)
    ], f"Sorting {sample}")

    temp_sam.unlink()

    # ---------- MARK DUPLICATES (CRITICAL) ----------
    run_cmd([
        "gatk", "MarkDuplicates",
        "-I", str(sorted_bam),
        "-O", str(dedup_bam),
        "-M", str(metrics),
        "--CREATE_INDEX", "true"
    ], f"MarkDuplicates {sample}")

    sorted_bam.unlink()  # save disk

    logging.info(f"{sample} GATK-ready BAM: {dedup_bam}")
    return dedup_bam


# ---------------- MAIN ----------------
def run_alignment(tumor_id: str, normal_id: str):
    logging.info("========== ALIGNMENT START ==========")
    check_bwa_index(REF_GENOME)

    tumor_r1, tumor_r2 = select_fastq(tumor_id)
    normal_r1, normal_r2 = select_fastq(normal_id)

    tumor_bam = align_reads(tumor_r1, tumor_r2, tumor_id)
    normal_bam = align_reads(normal_r1, normal_r2, normal_id)

    logging.info(f"Tumor BAM: {tumor_bam}")
    logging.info(f"Normal BAM: {normal_bam}")
    logging.info("ALIGNMENT COMPLETE")
    logging.info("=====================================")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="GATK-ready alignment")
    parser.add_argument("tumor", help="Tumor SRR ID")
    parser.add_argument("normal", help="Normal SRR ID")
    args = parser.parse_args()

    run_alignment(args.tumor.strip().upper(), args.normal.strip().upper())

