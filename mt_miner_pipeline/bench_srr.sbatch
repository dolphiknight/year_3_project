#!/bin/bash
#SBATCH --job-name=mt_bench
#SBATCH --partition=glacier
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --signal=B:TERM@300
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: sbatch bench_srr.sbatch <SRR_ID> [test_optimal_percent_args...]" >&2
    exit 1
fi

SRR_ID="$1"
shift
EXTRA_ARGS=("$@")

SCRIPT_DIR="/sci/labs/amirg05/amirg05/shared/projects/mt_miner/scripts/year_3_project/mt_miner_pipeline"
BENCH_SCRIPT="${SCRIPT_DIR}/test_optimal_percent.py"
OUT_DIR="${SCRIPT_DIR}/bench_results"
mkdir -p "${OUT_DIR}"

JOB_ID_SAFE="${SLURM_JOB_ID:-$$}"
TEMP_DIR="/tmp/mt_bench_${JOB_ID_SAFE}"
mkdir -p "${TEMP_DIR}"
export TMPDIR="${TEMP_DIR}"

CHILD_PID=""
SIGNALLED=0
EXIT_CODE=0

cleanup() {
    rm -rf "${TEMP_DIR}"
}

forward_signal() {
    SIGNALLED=1
    echo "[$(date '+%H:%M:%S')] Received termination signal; forwarding SIGTERM"
    if [[ -n "${CHILD_PID}" ]] && kill -0 "${CHILD_PID}" 2>/dev/null; then
        kill -TERM "${CHILD_PID}" 2>/dev/null || true
        wait "${CHILD_PID}" || EXIT_CODE=$?
    else
        EXIT_CODE=143
    fi
}

trap cleanup EXIT
trap forward_signal TERM INT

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

for tool in fastq-dump vdb-dump curl bwa samtools bcftools; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "Missing tool in PATH: ${tool}" >&2
        exit 1
    fi
done

OUT_TSV="${OUT_DIR}/bench_${SRR_ID}_${JOB_ID_SAFE}.tsv"
echo "[$(date '+%H:%M:%S')] Starting benchmark for ${SRR_ID} on $(hostname) -> ${OUT_TSV}"

python3 -u "${BENCH_SCRIPT}" \
    --srr "${SRR_ID}" \
    --temp-dir "${TEMP_DIR}" \
    --out-tsv "${OUT_TSV}" \
    "${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"}" &
CHILD_PID=$!

set +e
wait "${CHILD_PID}"
WAIT_RC=$?
if [[ "${SIGNALLED}" -eq 0 ]]; then
    EXIT_CODE="${WAIT_RC}"
fi
set -e

echo "[$(date '+%H:%M:%S')] Finished ${SRR_ID} (exit=${EXIT_CODE})"
exit "${EXIT_CODE}"


