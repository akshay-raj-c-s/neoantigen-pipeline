#!/usr/bin/env python3

#read README file

import argparse
import logging
from pathlib import Path
import sys
import os

# ---------------- CONFIG ----------------
from config import (
    READS_DIR, TRIM_DIR, RAW_QC_DIR, TRIM_QC_DIR,
    ALIGN_DIR, RESULTS_DIR, VEP_DIR, PEPTIDE_DIR,
    TMPDIR, REF_GENOME, PROTEIN_FASTA,
    SRA_TOOLS, FASTQC, TRIMMOMATIC, ADAPTERS, GATK, JAVA_OPTS,
    VEP_PATH, VEP_CACHE, GNOMAD_AF, GNOMAD_COMMON, PON, WXS_BED, PON,
    THREADS_FASTQ, THREADS_ALIGN, THREADS_MUTECT, THREADS_VEP
)

# ---------------- PIPELINE MODULES ----------------
from modules.srr_down import sra_download
from modules.qc_trim import run_smart_trimming, get_fastq_pair_or_trim_or_bam
from modules.align import run_alignment
from modules.mutect import run_mutect_pipeline
from modules.vep import run_vep
from modules.neoantigen import run_neoantigen_module

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")


# ---------------- MAIN PIPELINE ----------------
def main_pipeline(tumor_id: str, normal_id: str):
    logging.info("========== PIPELINE START ==========")

    # ---------------- STEP 1: SRA Download ----------------
    logging.info("Step 1 — SRA Download")
    for srr in [tumor_id, normal_id]:
        bam = ALIGN_DIR / f"{srr}.sorted.bam"
        trimmed_r1 = TRIM_DIR / f"{srr}_1_paired.fastq"
        trimmed_r2 = TRIM_DIR / f"{srr}_2_paired.fastq"
        raw_r1 = READS_DIR / f"{srr}_1.fastq"
        raw_r2 = READS_DIR / f"{srr}_2.fastq"

        if bam.exists() or (trimmed_r1.exists() and trimmed_r2.exists()) or (raw_r1.exists() and raw_r2.exists()):
            logging.info(f"{srr}: FASTQs or BAM exist → skipping SRA download")
        else:
            sra_download(srr)

    # ---------------- STEP 2–3: QC + Trimming ----------------
    logging.info("Step 2–3 — QC & Trimming")
    for srr in [tumor_id, normal_id]:
        r1, r2 = get_fastq_pair_or_trim_or_bam(srr)
        # Skip entire module if BAM exists or trimmed FASTQs + trimmed QC exist
        if r1 is None and r2 is None:
            logging.info(f"{srr}: Skipping QC/Trimming module")
            continue
        # Run QC/trimming
        run_smart_trimming(srr, srr)

    # ---------------- STEP 4: Alignment ----------------
    logging.info("Step 4 — Alignment")
    run_alignment(tumor_id, normal_id)

    # ---------------- STEP 5: MuTect2 Variant Calling ----------------
    logging.info("Step 5 — MuTect2 Variant Calling")
    run_mutect_pipeline(tumor_id, normal_id)

    # ---------------- STEP 6: VEP Annotation ----------------
    logging.info("Step 6 — VEP Annotation")
    pass_vcf = RESULTS_DIR / "somatic.PASS.vcf.gz"
    vep_vcf = run_vep(pass_vcf)

    # ---------------- STEP 7: Neoantigen Peptide Generation ----------------
    logging.info("Step 7 — Neoantigen Peptides")
    run_neoantigen_module(vep_vcf)

    logging.info("========== PIPELINE COMPLETE ==========")


# ---------------- ENTRY POINT ----------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Full restart-safe cancer pipeline")
    parser.add_argument("--tumor", required=True, help="Tumor SRR ID")
    parser.add_argument("--normal", required=True, help="Normal SRR ID")
    args = parser.parse_args()

    tumor_srr = args.tumor.strip().upper()
    normal_srr = args.normal.strip().upper()

    main_pipeline(tumor_srr, normal_srr)

