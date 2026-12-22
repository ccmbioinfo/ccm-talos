#!/usr/bin/env bash
#SBATCH --job-name=talos_run_hist
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=/hpf/largeprojects/tgnode/sandbox/rkhan/talos/logs/talos/%x.%A_%a.out
#SBATCH --error=/hpf/largeprojects/tgnode/sandbox/rkhan/talos/logs/talos/%x.%A_%a.err

set -euo pipefail

: "${TALOS_BASE:?Set TALOS_BASE before submitting this job}"
: "${SLURM_ARRAY_TASK_ID:?Submit as a Slurm array job (--array=1-N)}"

if (( $# != 2 )); then
    echo "Usage: $0 MONTHS_DIR COHORT" >&2
    exit 2
fi

MONTHS_DIR="$1"
COHORT="$2"
MONTH=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MONTHS_DIR/months.txt")
if [[ ! "$MONTH" =~ ^[0-9]{4}-[0-9]{2}$ ]]; then
    echo "Invalid or missing YYYY-MM at line $SLURM_ARRAY_TASK_ID of $MONTHS_DIR/months.txt: '$MONTH'" >&2
    exit 2
fi

MONTH_DIR="$MONTHS_DIR/$MONTH"
bash "$TALOS_BASE/repo/ccm-talos/scripts/run_hpf.slurm" \
    "$MONTH_DIR/talos_input.tsv" \
    "$MONTH_DIR" \
    "${COHORT}_${MONTH}" \
    "${MONTH}-01"
