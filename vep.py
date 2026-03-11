#!/usr/bin/env python3
"""
Step 6 — VEP Annotation (Variant-Level, Restart-Safe)

This version:
- Uses --pick to select one most severe consequence per variant
- Avoids transcript-level inflation
- Produces clean variant-level annotations
"""

import subprocess
import logging
from pathlib import Path
from config import VEP_PATH, VEP_CACHE, REF_GENOME, RESULTS_DIR, THREADS_VEP

# ------------------------------------------------
# Logging setup
# ------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s"
)

RESULTS_DIR.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------
def run_cmd(cmd, step_name):
    logging.info(f"[STEP] {step_name}")
    subprocess.run(cmd, check=True)


def file_valid(path: Path):
    return path.exists() and path.stat().st_size > 0


# ------------------------------------------------
def run_vep(pass_vcf: Path):

    logging.info("========== VEP ANNOTATION START ==========")
    logging.info(f"Using {THREADS_VEP} forks")

    out_dir = RESULTS_DIR / "vep"
    out_dir.mkdir(parents=True, exist_ok=True)

    final_vcf = out_dir / "vep_annotated.variant_level.vcf"
    final_gz = Path(str(final_vcf) + ".gz")
    final_index = Path(str(final_gz) + ".tbi")
    stats_file = out_dir / "vep_summary.html"

    # Skip if already completed
    if file_valid(final_gz) and final_index.exists():
        logging.info("VEP output already exists — skipping")
        return final_gz

    # Check input
    if pass_vcf.exists():
        input_vcf = pass_vcf
    elif Path(str(pass_vcf)).with_suffix(".vcf.gz").exists():
        input_vcf = Path(str(pass_vcf)).with_suffix(".vcf.gz")
    else:
        raise FileNotFoundError(f"VCF not found: {pass_vcf}")

    logging.info(f"Input VCF: {input_vcf}")

    temp_vcf = out_dir / "vep_tmp.vcf"

    # ------------------------------------------------
    # VEP COMMAND (Variant-Level Clean)
    # ------------------------------------------------
    cmd = [
        VEP_PATH,
        "--input_file", str(input_vcf),
        "--output_file", str(temp_vcf),
        "--vcf",

        # Cache / reference
        "--cache",
        "--dir_cache", str(VEP_CACHE),
        "--offline",
        "--fasta", str(REF_GENOME),

        #CRITICAL: Variant-level selection
        "--pick",

        # Functional annotations
        "--symbol",
        "--biotype",
        "--protein",
        "--uniprot",
        "--hgvs",
        "--numbers",

        # Pathogenicity
        "--sift", "b",
        "--polyphen", "b",

        # Population frequency
        "--af",
        "--max_af",

        # Performance
        "--fork", str(THREADS_VEP),

        "--stats_file", str(stats_file),
        "--force_overwrite"
    ]

    run_cmd(cmd, "Running VEP (Variant-Level --pick mode)")

    # Move to final only after success
    temp_vcf.rename(final_vcf)

    # Compress + index
    run_cmd(["bgzip", "-f", str(final_vcf)], "Compress VCF")
    run_cmd(["tabix", "-f", "-p", "vcf", str(final_gz)], "Index VCF")

    logging.info(f"VEP COMPLETE → {final_gz}")
    logging.info("==========================================")

    return final_gz


# ------------------------------------------------
if __name__ == "__main__":
    input_vcf = RESULTS_DIR / "somatic.PASS.vcf.gz"
    run_vep(input_vcf)
