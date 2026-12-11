# CCM Talos on HPF

This document records changes made in the CCM Talos fork (based on Talos 13.0.0) to support deployment
and validation on the SickKids HPF, along with setup instructions.

## CCM-specific changes

### PanelApp, OMIM integration, and retrospective evidence

The preparation workflow extends the PanelApp cache with OMIM disease panels built from the closest
non-future HPO release. It keeps the unmodified PanelApp download as `panelapp_YYYY-MM.json.bk` and
writes the combined PanelApp + OMIM cache to the usual `panelapp_YYYY-MM.json` path, so downstream
Talos inputs do not change. When `--evidence_date YYYY-MM-DD` is supplied:

- `DownloadClinVarFiles` fetches the matching monthly ClinVar archive snapshot (`YYYY-MM`).
- `DownloadPanelApp` queries the latest version of each panel on or before that date from the
  PanelApp API and builds OMIM panels from the closest non-future HPO release.
- Result timestamps (`first_tagged`, `evidence_last_updated`, category dates, phenotype match dates,
  and newly-green dates) use `TALOS_EVIDENCE_DATE` rather than the wall-clock execution date.

OMIM gene-panel associations use confidence `4`. This is a report category and source marker, not a
confidence higher than PanelApp Green (`3`). The cohort panel parser always admits OMIM associations
alongside PanelApp associations that meet `GeneratePanelData.confidence_level`; the default threshold
of `3` therefore includes PanelApp Green and OMIM. Talos retains a separate PanelApp-only confidence
for Green-history tracking, so OMIM support does not trigger a "newly Green" event or persist after
that support is removed.

The HTML confidence filter includes `🟣 OMIM` in addition to Green, Amber, Red, and Unknown. A mixed
result displays its highest PanelApp classification and the OMIM marker side by side (for example,
`🟢🟣`); filtering is multi-label, so mixed PanelApp/OMIM results remain visible when either filter
is checked. Expanded details list only panels relevant to that candidate gene.

### Participant-specific MOI and default panel fallback

- **Participant-specific MOI**: `UnifiedPanelAppParser` retains per-panel MOI (`panel_mois`) on genes,
  STRs, and CNV regions, and `ValidateMOI` evaluates each participant under the consensus MOI of only
  the panels applicable to that participant (plus custom panel `0` overrides).
- **`GeneratePanelData.default_panel_only_without_matches`** (default `false`): when `true`, the
  `default_panel` (e.g. Mendeliome `137`) is only applied to participants who have no HPO-matched
  panels (forced and custom panels do not count as matches), reducing false positives in participants
  with phenotype-matched panels.

### Structural variant enhancements

- **Intragenic exon duplications as LoF**: `run_sv_filtering.py` unions `PREDICTED_INTRAGENIC_EXON_DUP`
  into `lof` alongside `PREDICTED_LOF` so exon-duplication SVs are evaluated as LoF candidates.
- **Per-gene SV history**: `annotate_variant_dates_using_prior_results()` keys prior history on
  `(coordinate, gene)` rather than coordinate alone, so multi-gene SVs track panel confidence,
  phenotype match, and newly-green history independently per gene.

### HTML report enhancements

- **Per-sample call metrics (AD/DP/GQ)**: small-variant (including mito) results retain `AD`, `DP`,
  and `GQ` for carriers and their family members, displayed inline for the proband (`Alt/DP | GQ`)
  and beside each family member in the expanded row.
- **Candidates filter**: adds an `All / New or Updated / New` filter anchored to the run's evidence
  date (`run_date`), matching the update emojis.
- **SpliceAI2 component breakdown**: displays which splice component(s) (`donor gain`, `donor loss`,
  `acceptor gain`, `acceptor loss`) match `spliceai2_summary_score` (plus signed distance when encoded).

### VCF normalization and merging scripts

Per-family small-variant and SV/CNV normalization and cohort merging scripts (supporting DRAGEN,
pbsv, HiFiCNV, and Sawfish) live in
[`scripts/normalization_merging`](https://github.com/rohan-ah-khan/ccm-talos/tree/main/scripts/normalization_merging).

---

## Setup

Create the initial HPF directories and clone the CCM Talos repository beneath `repo`:

```bash
export TALOS_BASE=/path/to/talos

mkdir -p \
  "$TALOS_BASE/repo" \
  "$TALOS_BASE/resources/container" \
  "$TALOS_BASE/resources/reference" \
  "$TALOS_BASE/resources/prepared" \
  "$TALOS_BASE/config" \
  "$TALOS_BASE/scripts" \
  "$TALOS_BASE/tmp"

git clone https://github.com/rohan-ah-khan/ccm-talos \
  "$TALOS_BASE/repo/ccm-talos"
cd "$TALOS_BASE/repo/ccm-talos"
```

Talos requires a Singularity image (`.sif`) on HPF. **If an existing `talos_13.0.0.sif` is available**,
skip the container build steps below. Otherwise, build the Docker image on a machine with Docker,
transfer the archive, and convert it on HPF.

### Optional: Build a new container

#### 1. Build and check Docker locally

On a machine with Docker (from the repository root, using the root `Dockerfile`):

```bash
bash docker/scripts/build_docker.sh /path/to/output
```

#### 2. Transfer the Docker archive to HPF

```bash
scp /path/to/output/talos_13.0.0_amd64.tar \
    YOUR_HPF_LOGIN:/path/to/talos/resources/container/
```

#### 3. Build and validate Singularity on HPF

From the cloned repository in an interactive HPF compute session:

```bash
bash docker/scripts/build_singularity.sh \
    /path/to/talos/resources/container
```

A successful build ends with:

```text
[SUCCESS] TALOS Singularity image passed validation.
```

After validation succeeds, remove the temporary Docker archive and Singularity build cache:

```bash
rm "$TALOS_BASE/resources/container/talos_13.0.0_amd64.tar"
rm -r "$TALOS_BASE/resources/container/singularity/cache"
rm -r "$TALOS_BASE/resources/container/singularity/tmp"
rmdir "$TALOS_BASE/resources/container/singularity"
```

---

## Reference resource preparation

### 1. Standard Talos references

Run the upstream download script from `resources/reference`. It writes into the current directory
and resumes partial downloads if re-run:

```bash
export TALOS_BASE=/path/to/talos
cd "$TALOS_BASE/resources/reference"
bash "$TALOS_BASE/repo/ccm-talos/large_files/gather_files.sh"
```

(`preparation.nf` creates `ref.fa.fai` automatically if it is missing.)

### 2. Optional: AlphaGenome AVI and SpliceAI2 scores

Talos 13.0.0 supports AlphaGenome AVI (`avi_raw`, `avi_phred`) and SpliceAI2
(`spliceai2_summary_score`, `donor_gain`, `donor_loss`, `acceptor_gain`, `acceptor_loss`) natively
during `preparation.nf`. Neither dataset is downloaded by `gather_files.sh` due to licence terms.
**Once `preparation.nf` builds `resources/prepared/avi_snv_echtvar.zip` and
`resources/prepared/spliceai2.zip`, the raw inputs in `resources/reference/` are never read again
and can be deleted.**

#### AlphaGenome AVI (`avi_snv.zip`)

1. Accept DeepMind's Terms of Service and download `avi_scores_snvs_tabix.zip` (~88.5 GB) from the
   [AlphaGenome Downloads page](https://deepmind.google.com/science/alphagenome/downloads), and place
   it at `$TALOS_BASE/resources/reference/avi_snv.zip`.
   - *(HPF shortcut)*: If a bgzipped + tabix-indexed 6-column table
     (`#CHROM POS REF ALT raw_score PHRED`) is already on HPF, pack it uncompressed with:
     `zip -0 -j "$TALOS_BASE/resources/reference/avi_snv.zip" <table.tsv.gz> <table.tsv.gz.tbi>`.
2. After `preparation.nf` produces `$TALOS_BASE/resources/prepared/avi_snv_echtvar.zip`, remove
   `$TALOS_BASE/resources/reference/avi_snv.zip`. To disable AVI, set `avi_snv_echtvar = null` in
   `configs/hpf.config`.

#### SpliceAI2 (`spliceai2/snv` and `spliceai2/indel`)

1. Either download the precomputed scores from
   [illumina-ai/SpliceAI2-data](https://huggingface.co/datasets/illumina-ai/SpliceAI2-data) after
   accepting Illumina's non-commercial terms:
   ```bash
   hf auth login
   hf download illumina-ai/SpliceAI2-data \
     --repo-type dataset \
     --include "precomputed_scores_v2.0/*" \
     --local-dir "$TALOS_BASE/resources/reference/spliceai2_raw"
   ```
   and place/symlink the per-contig `snv/chrN.tsv.gz` and `indel/chrN.tsv.gz` tables under
   `$TALOS_BASE/resources/reference/spliceai2/{snv,indel}`, **or** split existing tabix-indexed
   `snv/all_chrs.tsv.gz` and `indel/all_chrs.tsv.gz` tables by chromosome:
   ```bash
   module load htslib
   OUT="$TALOS_BASE/resources/reference/spliceai2"
   mkdir -p "$OUT/snv" "$OUT/indel"
   for kind in snv indel; do
       src="${kind}/all_chrs.tsv.gz"
       header=$(gzip -dc "$src" | awk 'NR==1 { print; exit }')
       for chr in $(tabix -l "$src"); do
           case "$chr" in
               chr[1-9]|chr1[0-9]|chr2[0-2]|chrX|chrY)
                   { printf '%s\n' "$header"; tabix "$src" "$chr"; } | gzip -c > "${OUT}/${kind}/${chr}.tsv.gz"
                   ;;
           esac
       done
   done
   ```
2. After `preparation.nf` produces `$TALOS_BASE/resources/prepared/spliceai2.zip`, delete
   `$TALOS_BASE/resources/reference/spliceai2`. To disable SpliceAI2, set `spliceai2_echtvar = null`
   in `configs/hpf.config`.

---

## Running Talos on HPF

### Nextflow configuration

`configs/hpf.config` is layered on top of the repository's `nextflow.config`. It selects SLURM and
Singularity, points processes to `$TALOS_BASE/resources/container/talos_13.0.0.sif` and
`gatk_4.6.2.0.sif`, and routes temporary files below `$TALOS_BASE/tmp`. Always export `TALOS_BASE`
before submitting jobs:

```bash
export TALOS_BASE=/path/to/talos
```

### Run annotation preparation

Submit the preparation workflow through Slurm. With no date argument, it uses current evidence:

```bash
export TALOS_BASE=/path/to/talos
cd "$TALOS_BASE/repo/ccm-talos"
mkdir -p "$TALOS_BASE/logs/preparation"

sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/prepare_hpf.slurm
```

`preparation.nf` writes all prepared resources to `resources/prepared/` (including `ref.fa.fai` beside
`ref.fa` and pulling `resources/container/gatk_4.6.2.0.sif` via `PullGatkImage` when missing). To
prepare retrospective ClinVar, PanelApp, and OMIM/HPO resources, pass an evidence date in
`YYYY-MM-DD` format:

```bash
sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" \
  scripts/prepare_hpf.slurm 2023-10-01
```

### Run Talos analysis

Ensure your cohort TOML uses Talos 13 section names (`[RunSmallFiltering]`,
`[RunSmallFiltering.de_novo]`, `[RunSvFiltering]`, `mane_status` in `csq_string`, and
`HPOFlagging.max_ancestor_descendants`; see `docs/Migration-13.md` and `src/talos/example_config.toml`).

Talos takes a tab-separated input TSV (with optional `history`, `sv`, `sv_annotated`, `mito`, `str`,
`ext_ids`, `seqr_map` columns):

```text
cohort	path	type	pedigree	config	history
short_read_2026_12	/path/to/talos/cohorts/short_read/2026-12/joint.vcf.bgz	vcf	/path/to/talos/cohorts/short_read/2026-12/cohort.ped	/path/to/talos/config/talos.toml	/path/to/talos/results/short_read/previous/full_results.json
```

Submit the analysis via Slurm (`run_hpf.slurm` passes `--outdir` and validates outputs in
`<outdir>/<cohort>_analysis_YYYYMMDD/` plus `<outdir>/talos_input_YYYYMMDD.tsv`):

```bash
export TALOS_BASE=/path/to/talos
mkdir -p "$TALOS_BASE/logs/talos"
cd "$TALOS_BASE/repo/ccm-talos"

sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/run_hpf.slurm \
  /path/to/talos/cohorts/short_read/2026-12/talos_input.tsv \
  /path/to/talos/results/short_read/2026-12 \
  short_read_2026_12
```

Annotated shards are cached under `<outdir>/<cohort>_annotated/` and reused automatically on
subsequent runs. Pass a fourth `YYYY-MM-DD` argument to run with retrospective evidence.
