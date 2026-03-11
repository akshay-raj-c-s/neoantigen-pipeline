#!/usr/bin/env python3
"""
Step 5 — Mutect2 Somatic Variant Calling
Tumor–Normal WES workflow — restart safe
"""

import subprocess
import logging
from pathlib import Path
from config import (
    GATK, JAVA_OPTS, ALIGN_DIR, RESULTS_DIR,
    REF_GENOME, GNOMAD_AF, GNOMAD_COMMON,
    PON, WXS_BED, THREADS_MUTECT
)

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# ---------------- UTIL ----------------
def run_cmd(cmd, step):
    logging.info(f"[STEP] {step}")
    subprocess.run(cmd, check=True)

def file_ok(path):
    return path.exists() and path.stat().st_size > 0

def ensure_bam_index(bam):
    if not Path(str(bam) + ".bai").exists():
        run_cmd(["samtools", "index", str(bam)], f"Indexing {bam.name}")

def ensure_vcf_index(vcf):
    if not Path(str(vcf) + ".tbi").exists():
        run_cmd([GATK, "IndexFeatureFile", "-I", str(vcf)], f"Indexing {vcf.name}")

# ---------------- MUTECT2 ----------------
def run_mutect2(tumor_bam, normal_bam, tumor_id, normal_id):
    f1r2_tar = RESULTS_DIR / "f1r2.tar.gz"
    unfiltered_vcf = RESULTS_DIR / "somatic.unfiltered.vcf.gz"
    pass_vcf = RESULTS_DIR / "somatic.PASS.vcf.gz"

    # Skip only if final output exists
    if file_ok(pass_vcf):
        logging.info(" Mutect2 pipeline already completed — skipping")
        return f1r2_tar, unfiltered_vcf

    cmd = [
        GATK, "--java-options", JAVA_OPTS, "Mutect2",
        "-R", str(REF_GENOME),
        "-I", str(tumor_bam), "-tumor", tumor_id,
        "-I", str(normal_bam), "-normal", normal_id,
        "--germline-resource", str(GNOMAD_AF),
        "--panel-of-normals", str(PON),
        "--f1r2-tar-gz", str(f1r2_tar),
        "--native-pair-hmm-threads", str(THREADS_MUTECT),
        "-L", str(WXS_BED),
        "-O", str(unfiltered_vcf)
    ]

    run_cmd(cmd, "Mutect2")
    return f1r2_tar, unfiltered_vcf

# ---------------- ORIENTATION MODEL ----------------
def learn_orientation_model(f1r2_tar):
    model = RESULTS_DIR / "read-orientation-model.tar.gz"
    if file_ok(model):
        logging.info(" Orientation model exists — skipping")
        return model

    run_cmd(
        [GATK, "--java-options", JAVA_OPTS, "LearnReadOrientationModel",
         "-I", str(f1r2_tar), "-O", str(model)],
        "LearnReadOrientationModel"
    )
    return model

# ---------------- CONTAMINATION ----------------
def estimate_contamination(tumor_bam):
    pileups = RESULTS_DIR / "pileups.table"
    contam = RESULTS_DIR / "contamination.table"

    if file_ok(contam):
        logging.info("Contamination already estimated — skipping")
        return contam

    run_cmd(
        [GATK, "--java-options", JAVA_OPTS, "GetPileupSummaries",
         "-I", str(tumor_bam),
         "-V", str(GNOMAD_COMMON),
         "-L", str(WXS_BED),
         "-O", str(pileups)],
        "GetPileupSummaries"
    )

    run_cmd(
        [GATK, "--java-options", JAVA_OPTS, "CalculateContamination",
         "-I", str(pileups),
         "-O", str(contam)],
        "CalculateContamination"
    )

    return contam

# ---------------- FILTERING ----------------
def filter_calls(unfiltered_vcf, model, contam):
    filtered_vcf = RESULTS_DIR / "somatic.filtered.vcf.gz"
    pass_vcf = RESULTS_DIR / "somatic.PASS.vcf.gz"

    if file_ok(pass_vcf):
        logging.info(" PASS VCF exists — skipping filtering")
        return pass_vcf

    run_cmd(
        [GATK, "--java-options", JAVA_OPTS, "FilterMutectCalls",
         "-R", str(REF_GENOME),
         "-V", str(unfiltered_vcf),
         "--contamination-table", str(contam),
         "--ob-priors", str(model),
         "-L", str(WXS_BED),
         "-O", str(filtered_vcf)],
        "FilterMutectCalls"
    )

    run_cmd(
        [GATK, "SelectVariants",
         "-V", str(filtered_vcf),
         "--exclude-filtered",
         "-O", str(pass_vcf)],
        "Selecting PASS variants"
    )

    return pass_vcf

# ---------------- MAIN ----------------
def run_mutect_pipeline(tumor_id, normal_id):
    logging.info("========== MUTECT2 START ==========")

    # USE DEDUP BAMs (CRITICAL FIX)
    tumor_bam = ALIGN_DIR / f"{tumor_id}.dedup.bam"
    normal_bam = ALIGN_DIR / f"{normal_id}.dedup.bam"

    for bam in [tumor_bam, normal_bam]:
        if not bam.exists():
            raise FileNotFoundError(f"Missing BAM: {bam}")
        ensure_bam_index(bam)

    ensure_vcf_index(GNOMAD_AF)
    ensure_vcf_index(GNOMAD_COMMON)
    ensure_vcf_index(PON)

    f1r2, unfiltered = run_mutect2(tumor_bam, normal_bam, tumor_id, normal_id)
    model = learn_orientation_model(f1r2)
    contam = estimate_contamination(tumor_bam)
    pass_vcf = filter_calls(unfiltered, model, contam)

    logging.info(f"Final PASS VCF: {pass_vcf}")
    logging.info("MUTECT2 COMPLETE")

# ---------------- ENTRY ----------------
if __name__ == "__main__":
    t = input("Tumor ID: ").strip().upper()
    n = input("Normal ID: ").strip().upper()
    run_mutect_pipeline(t, n)

