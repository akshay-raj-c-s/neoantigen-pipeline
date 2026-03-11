#!/usr/bin/env python3
"""
Step 2–3 — Smart QC + Trimming (Restart-Safe)

Handles:
- BAM exists → skip module entirely
- Trimmed FASTQs + trimmed FastQC → skip module entirely
- Trimmed FASTQs only → run QC
- Raw FASTQs → run trimming + QC
"""

import subprocess
import logging
import sys
import os
from pathlib import Path
from config import (
    READS_DIR, TRIM_DIR, RAW_QC_DIR, TRIM_QC_DIR,
    TRIMMOMATIC, ADAPTERS, THREADS_FASTQ, FASTQC, TMPDIR, ALIGN_DIR
)

# ---------------- CONFIG ----------------
FASTQC_THREADS = THREADS_FASTQ
os.environ["TMPDIR"] = str(TMPDIR)

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")


# ----------------- HELPERS -----------------
def run_cmd(cmd, step):
    logging.info(f"[STEP] {step}")
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError:
        logging.error(f"Command failed: {' '.join(cmd)}")
        sys.exit(1)


def fastqc_done(fastq: Path, qc_dir: Path) -> bool:
    """Check if FastQC zip exists for a given FASTQ"""
    stem = fastq.stem
    return (qc_dir / f"{stem}_fastqc.zip").exists()


def run_fastqc(files, outdir):
    """Run FastQC only on files missing QC reports"""
    outdir.mkdir(parents=True, exist_ok=True)
    to_run = [f for f in files if not fastqc_done(f, outdir)]
    if not to_run:
        logging.info(f"FastQC reports exist — skipping ({outdir.name})")
        return
    cmd = [FASTQC, "-t", str(FASTQC_THREADS), "-o", str(outdir)] + [str(f) for f in to_run]
    run_cmd(cmd, f"FastQC on {len(to_run)} files")


def trim_pair(r1, r2):
    """Run Trimmomatic PE trimming, skip if trimmed files exist"""
    TRIM_DIR.mkdir(parents=True, exist_ok=True)
    out1 = TRIM_DIR / r1.name.replace(".fastq", "_paired.fastq")
    out2 = TRIM_DIR / r2.name.replace(".fastq", "_paired.fastq")
    if out1.exists() and out2.exists():
        logging.info(f"{r1.stem}: Trimmed FASTQs exist → skipping trimming")
        return out1, out2

    cmd = [
        "java", f"-Djava.io.tmpdir={TMPDIR}",
        "-jar", TRIMMOMATIC, "PE",
        "-threads", str(FASTQC_THREADS), "-phred33",
        str(r1), str(r2),
        str(out1), "/dev/null",
        str(out2), "/dev/null",
        f"ILLUMINACLIP:{ADAPTERS}:2:30:10",
        "LEADING:3", "TRAILING:3",
        "SLIDINGWINDOW:4:15",
        "MINLEN:36"
    ]
    run_cmd(cmd, f"Trimming {r1.name}")
    return out1, out2


def get_fastq_pair_or_trim_or_bam(srr):
    """
    Return R1/R2 FASTQ paths for a sample.
    Skip the entire module if BAM exists or if trimmed FASTQs AND trimmed FastQC exist.
    """
    trimmed_r1 = TRIM_DIR / f"{srr}_1_paired.fastq"
    trimmed_r2 = TRIM_DIR / f"{srr}_2_paired.fastq"
    raw_r1 = READS_DIR / f"{srr}_1.fastq"
    raw_r2 = READS_DIR / f"{srr}_2.fastq"
    bam = ALIGN_DIR / f"{srr}.sorted.bam"

    # BAM exists → skip module
    if bam.exists():
        logging.info(f"{srr}: BAM exists → skipping QC/Trimming module")
        return None, None

    # Trimmed FASTQs + trimmed QC exist → skip module
    qc1 = TRIM_QC_DIR / f"{trimmed_r1.stem}_fastqc.zip"
    qc2 = TRIM_QC_DIR / f"{trimmed_r2.stem}_fastqc.zip"
    if trimmed_r1.exists() and trimmed_r2.exists() and qc1.exists() and qc2.exists():
        logging.info(f"{srr}: Trimmed FASTQs and trimmed QC exist → skipping QC/Trimming module")
        return None, None

    # Trimmed FASTQs exist → use them
    if trimmed_r1.exists() and trimmed_r2.exists():
        logging.info(f"{srr}: Using TRIMMED FASTQs")
        return trimmed_r1, trimmed_r2

    # Raw FASTQs exist → use them
    if raw_r1.exists() and raw_r2.exists():
        logging.info(f"{srr}: Using RAW FASTQs")
        return raw_r1, raw_r2

    # Nothing exists → cannot continue
    raise FileNotFoundError(f"No FASTQs found for {srr}. Needed in {TRIM_DIR} or {READS_DIR}")


# ----------------- MAIN -----------------
def run_smart_trimming(tumor_id: str, normal_id: str):
    logging.info("========== SMART TRIMMING START ==========")

    # Ensure tools exist
    for tool, path in [("FastQC", FASTQC), ("Trimmomatic", TRIMMOMATIC)]:
        if not Path(path).exists():
            logging.error(f"{tool} not found at {path}")
            sys.exit(1)
        logging.info(f"{tool} found at {path}")

    # Ensure directories exist and writable
    for d in [READS_DIR, RAW_QC_DIR, TRIM_DIR, TRIM_QC_DIR, TMPDIR]:
        d.mkdir(parents=True, exist_ok=True)
        if not os.access(d, os.W_OK):
            logging.error(f"{d} not writable!")
            sys.exit(1)

    final_files = []

    for srr in [tumor_id, normal_id]:
        r1, r2 = get_fastq_pair_or_trim_or_bam(srr)
        if r1 is None and r2 is None:
            logging.info(f"{srr}: Skipping QC/Trimming module entirely")
            continue

        # If trimmed FASTQs exist but no QC, run only QC
        post_trim_files = []
        trimmed_r1 = TRIM_DIR / f"{srr}_1_paired.fastq"
        trimmed_r2 = TRIM_DIR / f"{srr}_2_paired.fastq"
        qc1 = TRIM_QC_DIR / f"{trimmed_r1.stem}_fastqc.zip"
        qc2 = TRIM_QC_DIR / f"{trimmed_r2.stem}_fastqc.zip"

        if trimmed_r1.exists() and trimmed_r2.exists() and (not qc1.exists() or not qc2.exists()):
            logging.info(f"{srr}: Trimmed FASTQs exist but missing QC → running FastQC only")
            post_trim_files = [trimmed_r1, trimmed_r2]
        elif not trimmed_r1.exists() or not trimmed_r2.exists():
            # Raw FASTQs → run trimming + post-trim QC
            trimmed_r1, trimmed_r2 = trim_pair(r1, r2)
            post_trim_files = [trimmed_r1, trimmed_r2]

        # Run FastQC on missing QC
        run_fastqc(post_trim_files, TRIM_QC_DIR)

        final_files.extend(post_trim_files)

    logging.info("SMART TRIMMING COMPLETE")
    logging.info("===========================================")
    return final_files


# ----------------- ENTRY POINT -----------------
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="QC + Trimming (tumor/normal)")
    parser.add_argument("--tumor", required=True, help="Tumor SRR ID")
    parser.add_argument("--normal", required=True, help="Normal SRR ID")
    args = parser.parse_args()
    run_smart_trimming(args.tumor.strip().upper(), args.normal.strip().upper())

