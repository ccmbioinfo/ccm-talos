# CCM Talos

This is the SickKids Centre for Computational Medicine (CCM) instance of **Talos** — a fork of
[populationgenomics/talos](https://github.com/populationgenomics/talos) (based on Talos 13.0.0) configured for
deployment and validation on the SickKids HPF.

Most of the core Talos functionality, workflows, and variant prioritisation logic remain the same as upstream
(see the [upstream documentation](https://populationgenomics.github.io/talos/) and
[Original_README.md](Original_README.md) for the full upstream guide). This fork adds CCM- and HPF-specific features
(detailed in [CCM-specific changes](#ccm-specific-changes) below), including:

- **OMIM disease panels & retrospective evidence (`--evidence_date`)** for point-in-time validation against historical
  ClinVar, PanelApp, and HPO/OMIM snapshots.
- **Participant-specific MOI** and using the default panel only as a fallback when a participant has no HPO-matched
  panels (`default_panel_only_without_matches`).
- **Structural variant enhancements**: intragenic exon duplications evaluated as LoF, per-gene SV history tracking, and
  SV caller + per-sample AD/DP/CN metrics.
- **HTML report enhancements**: per-sample call metrics (`AD`/`DP`/`GQ`), candidate status filter with emoji tooltips,
  SpliceAI2 component breakdown with distances, and optional `cohort_map` support (Cohort filter and per-cohort split
  HTML reports).
- **Normalization and cohort merging scripts** ([`scripts/normalization_merging`](scripts/normalization_merging)) for
  preparing per-family small-variant VCFs, SV/CNV VCFs (DRAGEN, pbsv, HiFiCNV, Sawfish), and PED/HPO files into
  Talos-ready cohort inputs.
- **HPF deployment configs and Slurm launchers** (`configs/hpf.config`, `configs/ccm_talos.toml`,
  `scripts/prepare_hpf.slurm`, `scripts/run_hpf.slurm`, and container build scripts).

---

## Overview

**Talos** is a scalable, open-source variant prioritisation tool designed to support automated reanalysis of genomic
data in rare disease. It identifies **candidate causative variants in known disease genes** by integrating static
annotations (e.g. population frequency, predicted consequence) with dynamic knowledge sources such as ClinVar and
PanelApp Australia. Talos applies a set of configurable, rule-based logic modules aligned with ACMG/AMP criteria and
prioritises variants consistent with expected mode of inheritance and, optionally, patient phenotype.

While Talos can be used for one-off reanalysis of individual families or cohorts, its core design is optimised for
**routine, cohort-scale reanalysis**. By comparing current annotations with prior results, Talos highlights **variants
that have become reportable due to newly available evidence**—such as new gene–disease or variant–disease
relationships—since the last analysis cycle. This enables timely identification of new diagnoses driven by emerging
knowledge, while maintaining a low manual review burden.

Talos is specifically intended to identify **variants in established disease genes that are likely to explain the
participant's condition**. It is not designed to detect novel candidate genes or to interpret variants of uncertain
significance outside the context of existing clinical knowledge. This focus improves specificity and supports use in
diagnostic and research reanalysis workflows.

A full description of the method and its validation in large clinical and research cohorts is available in the
publication in _Nature Medicine_: <https://www.nature.com/articles/s41591-026-04477-5>.

### When to Use Talos

Talos is best suited for scenarios where:

- You are performing **routine reanalysis** of undiagnosed individuals (e.g. monthly or quarterly)
- You want to detect **variants that have become reportable** due to updates in gene–disease or variant–disease knowledge
- You aim to **minimise the number of variants requiring manual review**, optimising for specificity over sensitivity
- You are working with **exome or genome sequencing data** from previously analysed research or clinical cohorts
- You need a scalable, reproducible pipeline for **family-based or cohort-scale analysis**

> NB. Talos has been explicitly designed for an iterative reanalysis loop, but is effective as a first-pass analysis tool.

Talos is **not currently designed** for:

- Identifying **novel candidate disease genes** or gene discovery
- Analysing **mosaic variants**, or variants outside standard clinical reporting regions
  - Mitochondrial analysis is limited to ClinVar pathogenic variants only.
  - STR analysis is limited to a joint callset made from STRipy JSON results (`src/talos/scripts/stripy_json_to_vcf.py`).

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

From the cloned repository on HPF, submit the Slurm job (or run with `bash` in an interactive compute session):

```bash
sbatch docker/scripts/build_singularity.sh \
    "$TALOS_BASE/resources/container"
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

Neither dataset is downloaded by `gather_files.sh` due to licence terms. To enable them, download
the raw files into `$TALOS_BASE/resources/reference/` before running `preparation.nf`:

- **AlphaGenome AVI**: download `avi_scores_snvs_tabix.zip` from the
  [AlphaGenome Downloads page](https://deepmind.google.com/science/alphagenome/downloads) (or pack a
  bgzipped + tabix-indexed table uncompressed with `zip -0`) and **rename it to**
  `$TALOS_BASE/resources/reference/avi_snv.zip` (`preparation.nf` checks for `avi_snv.zip` specifically
  and skips AVI if that exact filename is missing). `preparation.nf` encodes it into
  `$TALOS_BASE/resources/prepared/avi_snv_echtvar.zip`.
- **SpliceAI2**: download the precomputed GRCh38 scores from
  [illumina-ai/SpliceAI2-data](https://huggingface.co/datasets/illumina-ai/SpliceAI2-data) (per-contig
  `chrN.tsv.gz` tables for SNVs and indels). Talos expects
  `$TALOS_BASE/resources/reference/spliceai2/snv/` and
  `$TALOS_BASE/resources/reference/spliceai2/indel/`, and encodes them into
  `$TALOS_BASE/resources/prepared/spliceai2.zip`.

Once `preparation.nf` builds the two `.zip` archives in `resources/prepared/`, the raw files in
`resources/reference/` are no longer read and can be deleted. To disable either predictor, set
`avi_snv_echtvar = null` or `spliceai2_echtvar = null` in `configs/hpf.config`.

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

`preparation.nf` writes prepared resources to `resources/prepared/`, creates `ref.fa.fai` beside `ref.fa` if missing,
and pulls `resources/container/gatk_4.6.2.0.sif` via `PullGatkImage` when absent. To prepare retrospective ClinVar,
PanelApp, and OMIM/HPO resources, pass an evidence date in `YYYY-MM-DD` format:

```bash
sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" \
  scripts/prepare_hpf.slurm 2026-11-30
```

### Run Talos analysis

Ensure your cohort TOML uses Talos 13 section names (`[RunSmallFiltering]`,
`[RunSmallFiltering.de_novo]`, `[RunSvFiltering]`, `mane_status` in `csq_string`, and
`HPOFlagging.max_ancestor_descendants`; see `configs/ccm_talos.toml`, `docs/Migration-13.md`, and
`src/talos/example_config.toml`).

Talos takes a tab-separated input TSV with required columns `cohort`, `path`, `type`, `pedigree`, and `config`
(plus optional `history`, `sv`, `sv_annotated`, `mito`, `str`, `ext_ids`, `seqr_map`, and `cohort_map`; see
[HTML report enhancements](#html-report-enhancements) for `cohort_map` format):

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

---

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
- **SV caller and per-sample support metrics**: retains the originating `SV_CALLER` and per-sample
  `AD`, `DP`, and `CN` metrics through SV filtering and displays them in the HTML report.

### HTML report enhancements

- **Per-sample call metrics (AD/DP/GQ)**: small-variant (including mito) results retain `AD`, `DP`,
  and `GQ` for carriers and their family members, displayed inline for the proband (`Alt/DP | GQ`)
  and beside each family member in the expanded row.
- **Candidates filter**: adds an `All / New or Updated / New` filter anchored to the run's evidence
  date (`run_date`), matching the update emojis (with hover tooltips explaining each status emoji).
- **SpliceAI2 component breakdown**: displays which splice component(s) (`donor gain`, `donor loss`,
  `acceptor gain`, `acceptor loss`) match `spliceai2_summary_score` along with signed distances when encoded.
- **Sub-cohort filtering and split reports (`cohort_map`)**: optional TSV/CSV (first two columns `family_id`,
  `cohort`; extra columns such as `processed_date` are ignored) or JSON mapping `family_id` to sub-cohort adds a
  Cohort filter to the main HTML report and writes isolated per-cohort HTML reports alongside it, grouping unmapped
  families under `Other`.

### Normalization and cohort merging scripts

Per-family small-variant, SV/CNV (DRAGEN, pbsv, HiFiCNV, Sawfish), and PED/HPO normalization and unified
`families.tsv` cohort merging scripts live in
[`scripts/normalization_merging`](scripts/normalization_merging).

---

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
- **SV caller and per-sample support metrics**: retains the originating `SV_CALLER` and per-sample
  `AD`, `DP`, and `CN` metrics through SV filtering and displays them in the HTML report.

### HTML report enhancements

- **Per-sample call metrics (AD/DP/GQ)**: small-variant (including mito) results retain `AD`, `DP`,
  and `GQ` for carriers and their family members, displayed inline for the proband (`Alt/DP | GQ`)
  and beside each family member in the expanded row.
- **Candidates filter**: adds an `All / New or Updated / New` filter anchored to the run's evidence
  date (`run_date`), matching the update emojis (with hover tooltips explaining each status emoji).
- **SpliceAI2 component breakdown**: displays which splice component(s) (`donor gain`, `donor loss`,
  `acceptor gain`, `acceptor loss`) match `spliceai2_summary_score` along with signed distances when encoded.
- **Sub-cohort filtering and split reports (`cohort_map`)**: optional TSV/CSV (first two columns `family_id`,
  `cohort`; extra columns such as `processed_date` are ignored) or JSON mapping `family_id` to sub-cohort adds a
  Cohort filter to the main HTML report and writes isolated per-cohort HTML reports alongside it, grouping unmapped
  families under `Other`.

### Normalization and cohort merging scripts

Per-family small-variant, SV/CNV (DRAGEN, pbsv, HiFiCNV, Sawfish), and PED/HPO normalization and unified
`families.tsv` cohort merging scripts live in
[`scripts/normalization_merging`](scripts/normalization_merging).

---

## Citation

If you use Talos in your research or clinical workflow, please cite:

> Welland MJ, Ahlquist KD, De Fazio P, et al. _Scalable automated reanalysis of genomic data in research and clinical rare disease cohorts._ Nat Med (2026). https://doi.org/10.1038/s41591-026-04477-5

BibTeX:

```bibtex
@article{welland2026talos,
  title     = {Scalable automated reanalysis of genomic data in research and clinical rare disease cohorts},
  author    = {Welland, Matthew J and Ahlquist, KD and De Fazio, Paul and Austin-Tse, Christina and Pais, Lynn and Wedd, Laura and Bryen, Samantha and Rius, Rocio and Franklin, Michael and Hall, Giles and et al.},
  journal   = {Nature Medicine},
  year      = {2026},
  doi       = {10.1038/s41591-026-04477-5},
  url       = {https://doi.org/10.1038/s41591-026-04477-5},
}
```
