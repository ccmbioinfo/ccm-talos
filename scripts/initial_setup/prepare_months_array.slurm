#!/usr/bin/env bash
#SBATCH --job-name=talos_prep_hist
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=/hpf/largeprojects/tgnode/sandbox/rkhan/talos/logs/preparation/%x.%A_%a.out
#SBATCH --error=/hpf/largeprojects/tgnode/sandbox/rkhan/talos/logs/preparation/%x.%A_%a.err

set -euo pipefail

: "${TALOS_BASE:?Set TALOS_BASE before submitting this job}"
: "${SLURM_ARRAY_TASK_ID:?Submit as a Slurm array job (--array=1-N%2)}"

if (( $# != 1 )); then
    echo "Usage: $0 MONTHS_FILE" >&2
    exit 2
fi

MONTH=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1")
if [[ ! "$MONTH" =~ ^[0-9]{4}-[0-9]{2}$ ]]; then
    echo "Invalid or missing YYYY-MM at line $SLURM_ARRAY_TASK_ID of $1: '$MONTH'" >&2
    exit 2
fi

bash "$TALOS_BASE/repo/ccm-talos/scripts/prepare_hpf.slurm" "${MONTH}-01"
