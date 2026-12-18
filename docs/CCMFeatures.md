# CCM-specific features

This document describes the features added in the Centre for Computational Medicine (CCM) fork on top of
upstream [populationgenomics/talos](https://github.com/populationgenomics/talos) (Talos 13.0.0). For HPF setup and
running instructions, see [README.md](../README.md).

## PanelApp, OMIM integration, and retrospective evidence

The preparation workflow extends the PanelApp cache with OMIM disease panels built from the closest non-future HPO
release. It keeps the unmodified PanelApp download as `panelapp_YYYY-MM.json.bk` and writes the combined PanelApp +
OMIM cache to the usual `panelapp_YYYY-MM.json` path, so downstream Talos inputs do not change. When
`--evidence_date YYYY-MM-DD` is supplied:

- `DownloadClinVarFiles` fetches the matching monthly ClinVar archive snapshot (`YYYY-MM`).
- `DownloadPanelApp` queries the latest version of each panel on or before that date from the PanelApp API and builds
  OMIM panels from the closest non-future HPO release.
- Result timestamps (`first_tagged`, `evidence_last_updated`, category dates, phenotype match dates, and newly-green
  dates) use `TALOS_EVIDENCE_DATE` rather than the wall-clock execution date.

OMIM gene-panel associations use confidence `4`. This is a report category and source marker, not a confidence higher
than PanelApp Green (`3`). The cohort panel parser always admits OMIM associations alongside PanelApp associations that meet `GeneratePanelData.confidence_level`; the default threshold of `3` therefore includes PanelApp Green and OMIM. Talos retains a separate PanelApp-only confidence for Green-history tracking, so OMIM support does not trigger a
"newly Green" event or persist after that support is removed.

The HTML confidence filter includes `🟣 OMIM` in addition to Green, Amber, Red, and Unknown. A mixed result displays
its highest PanelApp classification and the OMIM marker side by side (for example, `🟢🟣`); filtering is multi-label,
so mixed PanelApp/OMIM results remain visible when either filter is checked. Expanded details list only panels relevant to that candidate gene.

## Participant-specific MOI and default panel fallback

- **Participant-specific MOI**: `UnifiedPanelAppParser` retains per-panel MOI (`panel_mois`) on genes, and CNV
  regions, and `ValidateMOI` evaluates each participant under the consensus MOI of only the panels applicable to that
  participant (plus custom panel `0` overrides).
- **`GeneratePanelData.default_panel_only_without_matches`** (default `false`; enabled in
  [`configs/ccm_talos.toml`](../configs/ccm_talos.toml)): when `true`, the `default_panel` (e.g. Mendeliome `137`) is
  only applied to participants who have no HPO-matched panels (forced and custom panels do not count as matches),
  reducing false positives in participants with phenotype-matched panels.

## Structural variant enhancements

- **Intragenic exon duplications as LoF**: `run_sv_filtering.py` unions `PREDICTED_INTRAGENIC_EXON_DUP` into `lof`
  alongside `PREDICTED_LOF` so exon-duplication SVs are evaluated as LoF candidates.
- **Per-gene SV history**: `annotate_variant_dates_using_prior_results()` keys prior history on `(coordinate, gene)`
  rather than coordinate alone, so multi-gene SVs track panel confidence, phenotype match, and newly-green history
  independently per gene.
- **SV caller and per-sample support metrics**: retains the originating `SV_CALLER` and per-sample `AD`, `DP`, and `CN` metrics through SV filtering and displays them in the HTML report.

## HTML report enhancements

- **Per-sample call metrics (AD/DP/GQ)**: small-variant results retain `AD`, `DP`, and `GQ` for
  carriers and their family members, displayed inline for the proband (`Alt/DP | GQ`) and beside each family member in
  the expanded row.
- **Candidates filter**: adds an `All / New or Updated / New` filter anchored to the run's evidence date (`run_date`),
  matching the update emojis (with hover tooltips explaining each status emoji).
- **SpliceAI2 component breakdown**: displays which splice component(s) (`donor gain`, `donor loss`, `acceptor gain`,
  `acceptor loss`) match `spliceai2_summary_score` along with signed distances when encoded.
- **Sub-cohort filtering and split reports (`cohort_map`)**: optional TSV/CSV (first two columns `family_id`, `cohort`; optional `seq_type` column is displayed in the Individual column when present, and other extra columns such as `processed_date` are ignored) or JSON mapping `family_id` to sub-cohort adds a Cohort filter to the main HTML report and writes isolated per-cohort HTML reports alongside it, grouping unmapped families under `Other`.
- **Combined multi-MOI rows**: when the same `(variant, gene)` in a participant passes multiple inheritance models (e.g. `AD` and `AR (Hom)`), `create_talos_html.py` collapses them into a single HTML row listing all matched MOIs while keeping comp-het partner variants, distinct genes, and `full_results.json` unchanged.
- **Warning flags & expanded-row formatting**: adds a `Low GQ` (`GQ < 20`) flag for small variants and hover tooltips on all warning flag badges; formats gnomAD AFs in scientific notation; widens the `Family Information` box with inline dot-separated collapsible `Phenotypes` (>20) and `Panels` (>10) lists; and sorts `Transcript Consequences` MANE-first, collapsed to the top 5 rows.

## Normalization and cohort merging scripts

Talos required VCFs and PED/HPO inputs in a specific format, so samples that come from different sequencing modalities or callers need to be normalized and merged first. Per-family small-variant, SV/CNV (DRAGEN, pbsv, HiFiCNV, Sawfish), and PED/HPO normalization and unified `families.tsv` cohort merging scripts live in [`scripts/normalization_merging`](../scripts/normalization_merging).

## HPF deployment configs and launchers

- [`configs/hpf.config`](../configs/hpf.config): Nextflow SLURM + Singularity overrides layered on `nextflow.config`.
- [`configs/ccm_talos.toml`](../configs/ccm_talos.toml): CCM cohort configuration template for Talos 13.
- [`scripts/prepare_hpf.slurm`](../scripts/prepare_hpf.slurm) & [`scripts/run_hpf.slurm`](../scripts/run_hpf.slurm):
  Slurm launchers for `preparation.nf` and `main.nf`.
- [`docker/scripts/`](../docker/scripts): Docker build/export and HPF Singularity conversion scripts.
