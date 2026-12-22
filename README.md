# CCM Talos

This repo is a fork of [populationgenomics/talos](https://github.com/populationgenomics/talos) (based on Talos 13.0.0) configured for deployment and validation on the SickKids HPF.

Most of the core Talos functionality, workflows, and variant prioritisation logic remain the same as upstream
(see the [upstream documentation](https://populationgenomics.github.io/talos/) and
[Original_README.md](Original_README.md) for the full upstream guide). For details on CCM- and HPF-specific additions
in this fork, see [docs/CCMFeatures.md](docs/CCMFeatures.md). 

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

A successful build ends with the following in the slurm outputs:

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

Once complete, in `$TALOS_BASE/resources/reference/gather_files.log` you should see:

```bash
[SUCCESS] All 14 downloads completed successfully.
```

### 2. Optional: AlphaGenome AVI and SpliceAI2 scores

Neither dataset is downloaded by `gather_files.sh` due to licence terms. To enable them, download
the raw files into `$TALOS_BASE/resources/reference/` before running `preparation.nf`:

- **AlphaGenome AVI**: download `avi_scores_snvs_tabix.zip` from the
  [AlphaGenome Downloads page](https://deepmind.google.com/science/alphagenome/downloads) and **rename it to**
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

`preparation.nf` writes prepared resources to `resources/prepared/`. To prepare retrospective ClinVar,
PanelApp, and OMIM/HPO resources, pass an evidence date in `YYYY-MM-DD` format:

```bash
sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" \
  scripts/prepare_hpf.slurm 2026-11-30
```

### Run Talos analysis

Talos takes a tab-separated input TSV with required columns `cohort`, `path`, `type`, `pedigree`, and `config`
(plus optional `history`, `sv`, `sv_annotated`, `mito`, `str`, `ext_ids`, `seqr_map`, and `cohort_map`):

- **Pedigree:** standard 6-column headerless PED with an optional 7th column of comma-separated HPO terms (see
  [`docs/Pedigree.md`](docs/Pedigree.md)). Sample names in the PED must match the sample names in the VCF(s).
- **VCF input:** while Talos can run on individual sample VCFs (`type = ss_vcf_dir`), we recommend merging into a single
  cohort VCF (`type = vcf`) so only one input needs to be tracked and managed. For normalizing and merging per-family
  VCFs and PED/HPO files, see [`scripts/normalization_merging/README.md`](scripts/normalization_merging/README.md).
- **Config:** cohort TOML defining filtering thresholds and rules; see [`configs/ccm_talos.toml`](configs/ccm_talos.toml)
  for the CCM cohort template (and [`docs/Configuration.md`](docs/Configuration.md) for all parameters).
- **Cohort map (optional):** TSV/CSV mapping `family_id` to sub-cohort (with optional `seq_type` displayed under
  `Family:` in the report) to enable the Cohort filter and per-cohort split HTML reports; see
  [docs/CCMFeatures.md](docs/CCMFeatures.md#html-report-enhancements) for format details.
- **History (optional):** path to a prior run's `*_full_results_*.json` so reanalysis carries forward `first_tagged`
  dates and flags newly reportable or updated candidates (leave blank for a first run; see
  [`docs/Reanalysis.md`](docs/Reanalysis.md)).

```text
cohort	path	type	pedigree	config	history
cohorta	/path/to/talos/cohorts/cohorta/joint.vcf.bgz	vcf	/path/to/talos/cohorts/cohorta/cohort.ped	/path/to/talos/config/talos.toml	/path/to/talos/results/cohorta/cohorta_analysis_20261101/cohorta_full_results_2026-11-01.json
```

See [`configs/example_talos_input.tsv`](configs/example_talos_input.tsv) for an example with all optional columns populated.

Submit the analysis via Slurm (`run_hpf.slurm` passes `--outdir` and validates outputs in
`<outdir>/<cohort>_analysis_YYYYMMDD/` plus `<outdir>/talos_input_YYYYMMDD.tsv`):

```bash
export TALOS_BASE=/path/to/talos
mkdir -p "$TALOS_BASE/logs/talos"
cd "$TALOS_BASE/repo/ccm-talos"

sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/run_hpf.slurm \
  /path/to/talos/cohorts/cohorta/talos_input.tsv \
  /path/to/talos/results/cohorta \
  cohorta_2026_12
```

Reuse the same output directory and `cohort` name across reanalysis cycles: each run writes into
its own dated `<outdir>/<cohort>_analysis_YYYYMMDD/` directory and generates a ready-to-use
`<outdir>/talos_input_YYYYMMDD.tsv` with `history` updated for the next cycle. Pass a fourth
`YYYY-MM-DD` argument to run with retrospective evidence.

## Initial Talos Cohort Setup
For the initial setup of an existing cohort with prior family processing dates, we recommend
seeding historical reanalysis dates first — see [`scripts/initial_setup/README.md`](scripts/initial_setup/README.md).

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
