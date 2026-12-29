import os
import re

DEFAULT_THREADS = 4
DEFAULT_BLOCK_SIZE = 3_000_000
DEFAULT_MIN_DEPTH = 500
DEFAULT_PLATEAU_A = 10
DEFAULT_MAX_PARALLEL = 5
DEFAULT_MEM = "12G"
DEFAULT_TIME = "04:00:00"
DEFAULT_PARTITION = "glacier"
DEFAULT_SLURM_SIGNAL = "B:TERM@300"
DEFAULT_MAX_RETRIES = 3
DEFAULT_RETRY_DELAY = 15.0
DEFAULT_DOWNLOAD_CONNECTIONS = 2
MAX_DOWNLOAD_CONNECTIONS = 6
DEFAULT_DOWNLOAD_TIMEOUT = 1800
DEFAULT_FASTQ_DUMP_TIMEOUT = 900
DEFAULT_CHECKPOINT_INTERVAL = 2
DEFAULT_EXCLUDE_EDGES = 0
ROWS_PER_READ_FASTQ = 4

DEFAULT_REF_FASTA = os.environ.get(
    "MT_MINER_REF_FASTA",
    "/sci/labs/amirg05/amirg05/shared/shared_genomes/hg38/hg38_chrM.fa",
)
DEFAULT_NUCLEAR_REF_FASTA = os.environ.get(
    "MT_MINER_NUCLEAR_REF_FASTA",
    "/sci/labs/amirg05/amirg05/shared/shared_genomes/hg38/hg38.fa",
)
DEFAULT_PROCESSED_ROOT = os.environ.get(
    "MT_MINER_PROCESSED_ROOT",
    "/sci/labs/amirg05/amirg05/shared/projects/mt_miner/processed_data",
)
DEFAULT_RESULTS_ROOT = os.environ.get(
    "MT_MINER_RESULTS_ROOT",
    "/sci/labs/amirg05/amirg05/shared/projects/mt_miner/scripts_results",
)
DEFAULT_CONDA_SH = os.environ.get("MT_MINER_CONDA_SH", "")
DEFAULT_CONDA_ENV = os.environ.get("MT_MINER_CONDA_ENV", "mt_miner_env")

EUTILS_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
SRR_PATTERN = re.compile(r"^[SED]RR[0-9]+$")
SRP_PATTERN = re.compile(r"^[SED]RP[0-9]+$")
SRX_PATTERN = re.compile(r"[SED]RX[0-9]+")
BIOSAMPLE_PATTERN = re.compile(r"SAM[NED][A-Z]?[0-9]+")
VALID_READ_MODES = ("both", "r1", "r2", "single")
REQUIRED_TOOLS = ("fastq-dump", "vdb-dump", "curl", "bwa", "samtools", "bcftools")




