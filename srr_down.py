#!/usr/bin/env python3
"""
Step 1 — SRA Download + FASTQ Conversion (Restart-Safe)
Skips download if FASTQs (raw or trimmed) or BAM exist
"""

import subprocess
import sys
from pathlib import Path
import shutil
from config import READS_DIR as OUTPUT_DIR, TRIM_DIR, ALIGN_DIR, SRA_TOOLS, THREADS_FASTQ, TMPDIR

# Ensure directories exist
for d in [OUTPUT_DIR, TRIM_DIR, ALIGN_DIR, TMPDIR]:
    d.mkdir(parents=True, exist_ok=True)

def get_executable(name):
    return str(Path(SRA_TOOLS) / name) if SRA_TOOLS else name

def any_file_exists(srr):
    """Check if raw FASTQs, trimmed FASTQs, or final BAM exist"""
    raw_r1 = OUTPUT_DIR / f"{srr}_1.fastq"
    raw_r2 = OUTPUT_DIR / f"{srr}_2.fastq"
    trimmed_r1 = TRIM_DIR / f"{srr}_1_paired.fastq"
    trimmed_r2 = TRIM_DIR / f"{srr}_2_paired.fastq"
    bam = ALIGN_DIR / f"{srr}.sorted.bam"
    return (raw_r1.exists() and raw_r2.exists()) or \
           (trimmed_r1.exists() and trimmed_r2.exists()) or \
           bam.exists()

def sra_file_exists(srr):
    sra_path = OUTPUT_DIR / srr / f"{srr}.sra"
    return sra_path.exists() and sra_path.stat().st_size > 1_000_000_000

def run_command(cmd):
    print(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode != 0:
        sys.exit(f" Command failed: {' '.join(cmd)}")
    print("Done")

def prefetch_sra(srr):
    if any_file_exists(srr):
        print(f"FASTQs or BAM exist — skipping SRA download for {srr}")
        return
    if sra_file_exists(srr):
        print(f"SRA exists — will convert to FASTQ for {srr}")
        return

    srr_dir = OUTPUT_DIR / srr
    lock_dir = srr_dir / f"{srr}.sra.lock"
    if lock_dir.exists():
        print(f"Found stale lock for {srr}, removing...")
        shutil.rmtree(lock_dir)

    print(f" Downloading {srr}")
    run_command([
        get_executable("prefetch"),
        "--resume", "yes",
        "--max-size", "500G",
        "--output-directory", str(OUTPUT_DIR),
        srr
    ])

def sra_to_fastq(srr):
    if any_file_exists(srr):
        print(f"FASTQs or BAM exist — skipping FASTQ conversion for {srr}")
        return

    sra_path = OUTPUT_DIR / srr / f"{srr}.sra"
    if not sra_path.exists():
        sys.exit(f"SRA missing for {srr}, cannot convert to FASTQ")

    run_command([
        get_executable("fasterq-dump"),
        str(sra_path),
        "-O", str(OUTPUT_DIR),
        "--split-files",
        "--threads", str(THREADS_FASTQ),
        "--temp", str(TMPDIR)
    ])

def cleanup_sra(srr):
    sra_dir = OUTPUT_DIR / srr
    if sra_dir.exists():
        print(f"Removing SRA folder for {srr}")
        shutil.rmtree(sra_dir)

def sra_download(srr):
    """Process a single SRR (restart-safe)"""
    srr = srr.upper()

    print(f"\n===== Processing {srr} =====")
    prefetch_sra(srr)
    sra_to_fastq(srr)
    cleanup_sra(srr)

