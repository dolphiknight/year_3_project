#!/bin/bash
#SBATCH --job-name=mt_miner
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo "Usage: sbatch --array=1-N slurm_worker.sbatch <RUN_SRR_PY> <SRR_FILE> <PROCESSED_ROOT> [RUN_SRR_ARGS...]" >&2
    exit 1
fi

RUN_SRR_SCRIPT="$1"
SRR_FILE="$2"
PROCESSED_ROOT="$3"
shift 3
PY_ARGS=("$@")

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    echo "Error: SLURM_ARRAY_TASK_ID is not set. Submit this script as a SLURM array job via submit_gse.py or sbatch --array." >&2
    exit 1
fi

if [[ ! -f "${RUN_SRR_SCRIPT}" ]]; then
    echo "Runner script not found: ${RUN_SRR_SCRIPT}" >&2
    exit 1
fi

if [[ ! -f "${SRR_FILE}" ]]; then
    echo "SRR file not found: ${SRR_FILE}" >&2
    exit 1
fi

SRR="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SRR_FILE}" | tr -d '\r\n')"
if [[ -z "${SRR}" ]]; then
    echo "Empty SRR at line ${SLURM_ARRAY_TASK_ID} in ${SRR_FILE}" >&2
    exit 1
fi

THREADS="${SLURM_CPUS_PER_TASK:-4}"
TEMP_DIR="${PROCESSED_ROOT}/_tmp/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "${TEMP_DIR}"
trap 'rm -rf "${TEMP_DIR}"' EXIT
export TMPDIR="${TEMP_DIR}"

if [[ -n "${MT_MINER_CONDA_SH:-}" && -f "${MT_MINER_CONDA_SH}" ]]; then
    set +u
    source "${MT_MINER_CONDA_SH}"
    conda activate "${MT_MINER_CONDA_ENV:-mt_miner_env}"
    set -u
elif command -v conda >/dev/null 2>&1; then
    set +u
    eval "$(conda shell.bash hook)"
    conda activate "${MT_MINER_CONDA_ENV:-mt_miner_env}"
    set -u
fi

for tool in fastq-dump bwa samtools bcftools; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "Missing tool in PATH: ${tool}" >&2
        exit 1
    fi
done

echo "[$(date '+%H:%M:%S')] Starting ${SRR} (task ${SLURM_ARRAY_TASK_ID})"
python3 -u "${RUN_SRR_SCRIPT}" \
    --srr "${SRR}" \
    --threads "${THREADS}" \
    --temp-dir "${TEMP_DIR}" \
    "${PY_ARGS[@]+"${PY_ARGS[@]}"}"
echo "[$(date '+%H:%M:%S')] Finished ${SRR}"



