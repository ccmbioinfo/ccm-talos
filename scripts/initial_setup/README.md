# Initial Cohort Setup (Historical History Bootstrap)

This is a one-time procedure to seed Talos reanalysis history (`first_tagged` dates) from each family's original
`processed_date` in the cohort map so that new and updated categories better represent the family's status. 
Intermediate runs stay under `$TALOS_BASE/results/initial_prep/`;
only the final history-backed current-day run lives directly under `$TALOS_BASE/results/`.

## Prerequisites

1. **Normalize and merge cohort inputs** (cohort small-variant VCF, optional SV/CNV VCF, cohort PED/HPO,
   and `cohort_map.tsv` with `processed_date` in `YYYY-MM-DD`): see
   [`../normalization_merging/README.md`](../normalization_merging/README.md).
2. **Set up Talos on HPF** (container, reference files, and cohort input TSV with `history` blank): see
   [`../../README.md`](../../README.md).

Set shared variables before running the steps below:

```bash
export TALOS_BASE=/path/to/talos
COHORT=my_cohort
INPUT_TSV="$TALOS_BASE/cohorts/$COHORT/talos_input.tsv"
INIT_DIR="$TALOS_BASE/results/initial_prep"
cd "$TALOS_BASE/repo/ccm-talos"
```

## 1. Prepare current day and run initial full-cohort baseline

Run current-day prep and annotate the full cohort once, keeping `<cohort>_annotated/` for reuse in
all historical runs:

```bash
sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/prepare_hpf.slurm

# After prep finishes:
sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/run_hpf.slurm \
  --keep-intermediates \
  "$INPUT_TSV" \
  "$INIT_DIR/current_baseline" \
  "${COHORT}_initial"
```

## 2. Generate per-month historical inputs

Split the cohort PED by `processed_date` (`YYYY-MM`), skipping families with missing dates or dates
in the current month (those are evaluated only on the final current-day run):

```bash
python3 scripts/initial_setup/setup_historical_runs.py \
  --input-tsv "$INPUT_TSV" \
  --annotated-dir "$INIT_DIR/current_baseline/${COHORT}_annotated" \
  --outdir "$INIT_DIR/months"
```

This writes `$INIT_DIR/months/months.txt` plus per-month `<YYYY-MM>/` directories containing a subsetted
PED, input TSV, and symlink to `<cohort>_annotated`.

## 3. Prepare all historical months

Throttle concurrency (`%2`) so NCBI ClinVar and PanelApp Australia APIs are not rate-limited:

```bash
N=$(wc -l < "$INIT_DIR/months/months.txt")
sbatch --array=1-"$N"%2 --export=ALL,TALOS_BASE="$TALOS_BASE" \
  scripts/initial_setup/prepare_months_array.slurm \
  "$INIT_DIR/months/months.txt"
```

## 4. Run Talos for all historical months

Each array task evaluates only that month's families at `YYYY-MM-01`, reusing the symlinked
`<cohort>_annotated` directory:

```bash
N=$(wc -l < "$INIT_DIR/months/months.txt")
sbatch --array=1-"$N" --export=ALL,TALOS_BASE="$TALOS_BASE" \
  scripts/initial_setup/run_months_array.slurm \
  "$INIT_DIR/months" \
  "$COHORT"
```

## 5. Combine monthly results JSONs

Merge all monthly `*_full_results_*.json` outputs into a single history:

```bash
python3 scripts/initial_setup/merge_talos_results.py \
  -o "$INIT_DIR/combined_history.json" \
  "$INIT_DIR"/months/*/"${COHORT}"_analysis_*/*"${COHORT}"_full_results_*.json
```

## 6. Run final current-day Talos under `$TALOS_BASE/results`

Point `history` in a copy of `talos_input.tsv` to `$INIT_DIR/combined_history.json` and run
`scripts/run_hpf.slurm` normally (without `--keep-intermediates`):

```bash
# Create input TSV with history = $INIT_DIR/combined_history.json, e.g. $INIT_DIR/talos_input_final.tsv
sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/run_hpf.slurm \
  "$INIT_DIR/talos_input_final.tsv" \
  "$TALOS_BASE/results" \
  "${COHORT}_final"
```

Once the final report under `$TALOS_BASE/results/${COHORT}_analysis_YYYYMMDD/` is verified,
`$TALOS_BASE/results/initial_prep/` can be deleted.

## Ongoing runs and adding new samples

TODO: document routine reanalysis and adding new samples.
