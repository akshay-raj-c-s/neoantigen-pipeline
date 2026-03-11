#!/usr/bin/env python3
"""
Step 7 — Neoantigen Peptide Generator
Generates MATCHED mutant + wild-type peptides
(Required for MHCflurry WT vs MUT comparison)
"""

import logging
import gzip
from pathlib import Path
from Bio import SeqIO
from config import PROTEIN_FASTA, RESULTS_DIR

# ---------------- CONFIG ----------------
PEP_LENGTHS = (8, 9, 10, 11)

NONSYN = {
    "missense_variant",
    "frameshift_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "inframe_insertion",
    "inframe_deletion"
}

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s"
)

# ------------------------------------------------
def open_vcf(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def load_proteins():
    logging.info("Loading reference proteins...")
    proteins = {
        rec.id.split(".")[0]: str(rec.seq)
        for rec in SeqIO.parse(PROTEIN_FASTA, "fasta")
    }
    logging.info(f"{len(proteins)} proteins loaded")
    return proteins


def parse_csq_header(vcf):
    for line in vcf:
        if line.startswith("##INFO=<ID=CSQ"):
            fmt = line.split("Format: ")[1].strip().rstrip('">')
            cols = fmt.split("|")
            return {name: i for i, name in enumerate(cols)}
        if line.startswith("#CHROM"):
            break
    raise RuntimeError("CSQ header not found")


# ------------------------------------------------
def run_neoantigen_module(vep_vcf: Path):

    out_dir = RESULTS_DIR / "peptides"
    out_dir.mkdir(parents=True, exist_ok=True)

    mut_fasta = out_dir / "neoantigen_mutant.fasta"
    wt_fasta  = out_dir / "neoantigen_wildtype.fasta"

    if mut_fasta.exists() and wt_fasta.exists():
        logging.info(" Peptide FASTAs already exist — skipping")
        return

    proteins = load_proteins()
    seen = set()

    count_vars = 0
    count_pep = 0

    with open_vcf(vep_vcf) as vcf, \
         open(mut_fasta, "w") as mut_out, \
         open(wt_fasta, "w") as wt_out:

        idx = parse_csq_header(vcf)

        i_cons = idx["Consequence"]
        i_gene = idx["Gene"]
        i_pos  = idx["Protein_position"]
        i_aa   = idx["Amino_acids"]
        i_prot = idx.get("Protein") or idx.get("ENSP")

        for line in vcf:
            if line.startswith("#"):
                continue

            info = line.split("\t")[7]
            csq = next((x[4:] for x in info.split(";") if x.startswith("CSQ=")), None)
            if not csq:
                continue

            for entry in csq.split(","):
                parts = entry.split("|")

                if not any(c in NONSYN for c in parts[i_cons].split("&")):
                    continue

                ensp = parts[i_prot].split(".")[0]
                if ensp not in proteins:
                    continue

                try:
                    pos = int(parts[i_pos].split("-")[0]) - 1  # 0-based
                    ref, alt = parts[i_aa].split("/")
                except:
                    continue

                prot_seq = proteins[ensp]
                if pos < 0 or pos >= len(prot_seq):
                    continue
                if prot_seq[pos] != ref:
                    continue

                # Build mutant protein
                mut_seq = prot_seq[:pos] + alt + prot_seq[pos+1:]
                count_vars += 1

                for L in PEP_LENGTHS:
                    for start in range(pos - L + 1, pos + 1):
                        end = start + L
                        if start < 0 or end > len(prot_seq):
                            continue

                        wt_pep  = prot_seq[start:end]
                        mut_pep = mut_seq[start:end]

                        if wt_pep == mut_pep:
                            continue
                        if alt not in mut_pep:
                            continue

                        key = (ensp, start, L)
                        if key in seen:
                            continue
                        seen.add(key)

                        count_pep += 1
                        header = (
                            f"pep{count_pep}|{ensp}|{parts[i_gene]}"
                            f"|pos{pos+1}|{ref}>{alt}"
                        )

                        mut_out.write(f">{header}|MUT\n{mut_pep}\n")
                        wt_out.write(f">{header}|WT\n{wt_pep}\n")

                if count_vars % 5000 == 0:
                    logging.info(
                        f"Processed {count_vars} variants → {count_pep} peptides"
                    )

    logging.info(f"Final peptides: {count_pep}")
    logging.info(f"Saved → {mut_fasta}")
    logging.info(f"Saved → {wt_fasta}")


# ------------------------------------------------
if __name__ == "__main__":
    vcf = RESULTS_DIR / "vep/vep_annotated.vcf.gz"
    run_neoantigen_module(vcf)

