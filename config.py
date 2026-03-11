from pathlib import Path
import os

# ================= BASE =================
BASE = Path("/home/user/bi")

# ================= PATHS =================
READS_DIR      = BASE / "reads"
TRIM_DIR       = BASE / "results/trimmed"
RAW_QC_DIR     = BASE / "results/raw_qc"
TRIM_QC_DIR    = BASE / "results/trim_qc"
ALIGN_DIR      = BASE / "aligned"
RESULTS_DIR    = BASE / "results"
VEP_DIR        = RESULTS_DIR / "vep"
PEPTIDE_DIR    = RESULTS_DIR / "peptides"   # FIXED NAME
TMP_SORT_DIR   = BASE / "tmp_sort"          # FIXED NAME
TMP_FASTQ_DIR  = READS_DIR / "tmp"          # for fasterq temp
TMPDIR         = BASE / "tmp"               #FastQC Trimmomatic
ALIGN_TMP_DIR  = ALIGN_DIR / "sort_tmp"     # sorting temp


# Create dirs automatically
for d in [READS_DIR, RAW_QC_DIR, TRIM_DIR, TRIM_QC_DIR , TMPDIR, ALIGN_TMP_DIR, ALIGN_DIR, RESULTS_DIR,
          VEP_DIR, PEPTIDE_DIR, TMP_SORT_DIR, TMP_FASTQ_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# ================= REFERENCE =================
REF_GENOME     = BASE / "reference/hg38/hg38.fa"
PROTEIN_FASTA  = BASE / "reference/proteins/Homo_sapiens.GRCh38.pep.all.fa"

# ================= TOOLS =================
SRA_TOOLS   = "/home/user/apps/sratoolkit.3.3.0-ubuntu64/bin"
FASTQC = "/usr/bin/fastqc" 
TRIMMOMATIC = "/home/user/apps/Trimmomatic-0.39/trimmomatic-0.39.jar"
ADAPTERS    = "/home/user/apps/Trimmomatic-0.39/adapters/TruSeq3-PE.fa"
GATK        = "/home/user/apps/gatk-4.6.2.0/gatk"
VEP_PATH    = "/home/user/apps/ensembl-vep/vep"
VEP_CACHE   = "/home/user/apps/vep_cache"

# ================= MUTECT SUPPORT FILES =================
GNOMAD_AF = BASE / "reference/mutect2_supporting_files/af-only-gnomad.hg38.vcf.gz"
GNOMAD_COMMON = BASE/ "reference/mutect2_supporting_files/small_exac_common_3.hg38.vcf.gz"
PON = BASE/ "reference/mutect2_supporting_files/1000g_pon.hg38.vcf.gz"               # Panel of Normals
WXS_BED = BASE/ "reference/mutect2_supporting_files/wxs_targets.bed"                 # Exome capture targets

# ================= THREAD MANAGEMENT =================
TOTAL_THREADS = os.cpu_count() or 4
SAFE_THREADS  = max(2, int(TOTAL_THREADS * 0.75))  # Leave CPU free


def allocate_threads(weight: int) -> int:
    """
    weight:
    3 = heavy (fastq conversion, alignment)
    2 = medium (Mutect2, VEP)
    1 = light (Python steps)
    """
    base = SAFE_THREADS / 3
    return max(1, min(int(base * weight), SAFE_THREADS))


THREADS_FASTQ  = allocate_threads(3)
THREADS_ALIGN  = allocate_threads(3)
THREADS_MUTECT = allocate_threads(2)
THREADS_VEP    = allocate_threads(2)
THREADS_PYTHON = allocate_threads(1)




MEM_PER_THREAD = "1G"  # Samtools memory per thread, adjust based on total RAM


# ================= JAVA MEMORY AUTO-SCALE =================
# Use 60% of RAM safely
try:
    import psutil
    RAM_GB = psutil.virtual_memory().total // (1024**3)
except:
    RAM_GB = 16

JAVA_MEM = max(4, int(RAM_GB * 0.6))
JAVA_OPTS = f"-Xmx{JAVA_MEM}g"

# ================= SRA TOOL BINARIES =================
FASTERQ = f"{SRA_TOOLS}/fasterq-dump"
PREFETCH = f"{SRA_TOOLS}/prefetch"


