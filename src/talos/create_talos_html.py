"""
Methods for taking the final output and generating static report content

This is another total rewrite, which tries to fit some resource-friendly
frontage onto the report, so that it loads in good time.

If there's a common prefix (e.g. by year), we split the data into sub-reports,
but we don't need to keep paring it down and down
"""

import json
import math
import re
from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import dataclass
from os.path import join
from pathlib import Path
from typing import Any

import jinja2
import pandas as pd
from cloudpathlib.anypath import to_anypath
from loguru import logger

from talos.config import config_retrieve
from talos.models import (
    MIN_GQ,
    GeneDetail,
    PanelApp,
    PanelShort,
    RegionDetail,
    ReportVariant,
    ResultData,
    ShortTandemRepeat,
    SmallVariant,
    StrDetail,
    StructuralVariant,
)
from talos.omim_panel import OMIM_CONFIDENCE
from talos.static_values import get_evidence_date
from talos.utils import generate_summary_stats, read_json_from_path

JINJA_TEMPLATE_DIR = Path(__file__).absolute().parent / 'templates'
MIN_REPORT_SIZE: int = 10
MAX_REPORT_SIZE: int = 200

# above this length we trim the actual bases to just an int
MAX_INDEL_LEN: int = 10

# regex pattern - number, number, not-number
KNOWN_YEAR_PREFIX = re.compile(r'\d{2}\D')
CDNA_SQUASH = re.compile(r'(?P<type>ins|del)(?P<bases>[ACGT]+)$')
MEAN_SLASH_SAMPLE = 'Mean/sample'
OTHER_COHORT = 'Other'
SAFE_FILENAME_CHARS = re.compile(r'[^A-Za-z0-9._-]+')

# emoji source https://tools.picsart.com/text/emojis/
CONFIDENCE_EMOJI: dict[int, str] = {4: '🟣', 3: '🟢', 2: '🟡', 1: '🔴'}

# Show the highest applicable PanelApp classification, followed by the separate OMIM source marker.
PANELAPP_DISPLAY_PRIORITY = (3, 2, 1)
REASON_EMOJIS = {
    'new': '➕',  # noqa: RUF001
    'clinvar': '💫',
    'pheno': '🎯',
    'green': '🚦',
}
REASON_EMOJI_DESCRIPTIONS = {
    'new': 'Additional category assigned in this run',
    'clinvar': 'ClinVar star count increased',
    'pheno': 'Newly phenotype-matched',
    'green': 'Newly Green in PanelApp',
}
FLAG_DESCRIPTIONS: dict[str, str] = {
    'Low GQ': f'Genotype quality (GQ) is below {MIN_GQ}.',
    'AB Ratio': 'Allele balance is outside expected ranges (≤0.15 overall, outside 0.25–0.75 for het, or ≤0.85 for hom).',
    'Low Read Depth': (
        'Read depth (DP) is below the minimum threshold (default: 10); ClinVar P/LP calls are retained with this flag.'
    ),
    'Low Alt Support': 'Alternate allele read count (AD) is below the minimum threshold (default: 5).',
    'Ambiguous Cat.1 MOI': (
        'ClinVar P/LP variant reported under a dominant model in a gene associated with both dominant and recessive '
        'inheritance.'
    ),
    'Affected female with heterozygous variant in XLR gene': (
        'Heterozygous call in an affected female for a biallelic/X-linked recessive gene.'
    ),
}

# the labelled SV VCF's gnomAD SV ID (run_sv_filtering writes gnomad_sv_ID; INFO keys are lowercased on read)
GNOMAD_SV_KEY = 'gnomad_sv_id'
# SVAFotate IDs look like gnomAD-SV_v3_DEL_chr1_143f6519; the gnomAD browser wants DEL_chr1_143f6519
GNOMAD_SV_ID_PREFIX = re.compile(r'^gnomAD-SV_v\d+_')


def gnomad_sv_browser_id(svid: str) -> str:
    """The gnomAD browser's ID for an SVAFotate gnomAD SV ID: gnomAD-SV_v3_DEL_chr1_143f6519 -> DEL_chr1_143f6519"""
    return GNOMAD_SV_ID_PREFIX.sub('', svid)


def format_af(value: Any) -> str:
    """Format an allele frequency in scientific notation (e.g. 3.21e-6), keeping exact zero as '0'."""
    if value is None:
        return 'N/A'
    try:
        af = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(af):
        return 'N/A'
    if af == 0:
        return '0'
    mantissa, exp = f'{af:.2e}'.split('e')
    return f'{mantissa}e{int(exp)}'


def parse_ids_from_file(ext_id_file: str | None) -> dict[str, str] | None:
    """
    Reads a file containing external IDs and returns a dictionary mapping
    this can be headerless TSV, CSV, in which case the two columns are Sample ID (in VCF/MT) and an external ID
    If provided in JSON format, this must be a dictionary of Sample ID -> External ID
    """

    # escape if there was nothing provided, or the file doesn't exist
    if ext_id_file is None:
        return None
    if not to_anypath(ext_id_file).exists():
        logger.warning(f'External ID file {ext_id_file} does not exist or was not accessible, skipping')
        return None

    id_mapping: dict[str, str] = {}

    file_as_path = to_anypath(ext_id_file)
    if (suffix := file_as_path.suffix) == '.json':
        # read the JSON file as a dictionary
        id_mapping = read_json_from_path(ext_id_file)
        if not isinstance(id_mapping, dict):
            raise ValueError(f'Expected a dictionary in {ext_id_file}, got {type(id_mapping)}')

    elif suffix in ['.tsv', '.csv']:
        delimiter = ',' if suffix == '.csv' else '\t'
        with file_as_path.open(encoding='utf-8') as handle:
            for line in handle:
                # skip empty lines
                if not line.strip():
                    continue
                # split the line into two parts
                parts = line.strip().split(delimiter)
                if len(parts) != 2:
                    raise ValueError(f'Expected two columns in {ext_id_file}, got {len(parts)}')
                sample_id, ext_id = parts
                id_mapping[sample_id] = ext_id

    else:
        raise ValueError(f'Unsupported file format: {ext_id_file} - expected JSON, TSV or CSV, with correct extension.')

    return id_mapping


def known_date_prefix_check(all_results: ResultData, external_id_map: dict[str, str]) -> list[str]:
    """Check for known date prefixes in the results. This acts on the external IDs, and fits a CPG use-case."""

    known_prefixes: dict[str, int] = defaultdict(int)
    for sample_id in all_results.results:
        if sample_id in external_id_map and (match := KNOWN_YEAR_PREFIX.match(external_id_map[sample_id])):
            known_prefixes[match.group()[0:2]] += 1
        else:
            logger.info('There is no consistent sample ID prefix')
            return []

    logger.info(f'Sample distribution by prefix: {dict(known_prefixes)}')
    return sorted(known_prefixes.keys())


def parse_cohort_map(cohort_map_file: str | None) -> tuple[dict[str, str] | None, dict[str, str]]:
    """
    Read a mapping of family ID -> sub-cohort name (and optional family ID -> seq_type) from a JSON, TSV, or CSV file.
    Skips blank lines, comment lines starting with '#', and an optional header row.
    """
    if cohort_map_file is None:
        return None, {}
    file_as_path = to_anypath(cohort_map_file)
    if not file_as_path.exists():
        logger.warning(f'Cohort map file {cohort_map_file} does not exist or was not accessible, skipping')
        return None, {}

    cohort_mapping: dict[str, str] = {}
    seq_type_mapping: dict[str, str] = {}
    suffix = file_as_path.suffix.lower()
    if suffix == '.json':
        raw = read_json_from_path(cohort_map_file)
        if not isinstance(raw, dict):
            raise ValueError(f'Expected a dictionary in {cohort_map_file}, got {type(raw)}')
        for family_id, subcohort in raw.items():
            fam = str(family_id).strip()
            coh = str(subcohort).strip() if subcohort is not None else ''
            if fam and coh:
                cohort_mapping[fam] = coh
    elif suffix in ['.tsv', '.csv']:
        delimiter = ',' if suffix == '.csv' else '\t'
        header_family_cols = {'family', 'family_id', 'fid'}
        header_cohort_cols = {'cohort', 'subcohort', 'sub_cohort', 'group', 'study', 'project'}
        seen_first_row = False
        seq_type_idx: int | None = None
        with file_as_path.open(encoding='utf-8') as handle:
            for line in handle:
                stripped = line.strip()
                if not stripped or stripped.startswith('#'):
                    continue
                parts = [part.strip() for part in line.rstrip('\r\n').split(delimiter)]
                if len(parts) < 2:
                    raise ValueError(f'Expected at least two columns in {cohort_map_file}, got {len(parts)}')
                family_id, subcohort = parts[0], parts[1]
                if not seen_first_row:
                    seen_first_row = True
                    lowered = [part.lower() for part in parts]
                    if family_id.lower() in header_family_cols and subcohort.lower() in header_cohort_cols:
                        if 'seq_type' in lowered:
                            seq_type_idx = lowered.index('seq_type')
                        continue
                if family_id and subcohort:
                    cohort_mapping[family_id] = subcohort
                if family_id and seq_type_idx is not None and len(parts) > seq_type_idx and parts[seq_type_idx]:
                    seq_type_mapping[family_id] = parts[seq_type_idx]
    else:
        raise ValueError(
            f'Unsupported file format: {cohort_map_file} - expected JSON, TSV or CSV, with correct extension.',
        )

    return cohort_mapping, seq_type_mapping


def _sanitize_cohort_filename(subcohort: str) -> str:
    """Convert a sub-cohort name into a filesystem-safe filename token."""
    return SAFE_FILENAME_CHARS.sub('_', subcohort).strip('._') or 'cohort'


def _compute_subcohort_family_breakdown(sub_results: dict[str, Any]) -> dict[str, int]:
    """Compute family size, sex, and affected counts for the families present in a sub-cohort."""
    breakdown: dict[str, int] = defaultdict(int)
    seen_families: set[str] = set()
    for sample_id, content in sub_results.items():
        family_id = content.metadata.family_id or sample_id
        if family_id in seen_families:
            continue
        seen_families.add(family_id)
        members = content.metadata.members
        breakdown[str(len(members))] += 1
        for member in members.values():
            sex_val = member.sex.value if hasattr(member.sex, 'value') else str(member.sex)
            breakdown[sex_val] += 1
            if member.affected:
                breakdown['affected'] += 1
    return dict(breakdown)


def split_data_by_cohort_map(
    all_results: ResultData,
    cohort_map: dict[str, str],
    output_filepath: str,
) -> list[tuple[ResultData, str, str]]:
    """
    Split a combined ResultData into per-subcohort ResultData subsets using a family_id -> subcohort mapping.
    Families absent from `cohort_map` are assigned to 'Other'.
    """
    grouped: dict[str, dict[str, Any]] = defaultdict(dict)
    for sample_id, content in all_results.results.items():
        subcohort = cohort_map.get(content.metadata.family_id, OTHER_COHORT)
        grouped[subcohort][sample_id] = content

    ordered_subcohorts = sorted(grouped.keys(), key=lambda name: (name == OTHER_COHORT, name.lower()))
    output_path = Path(output_filepath)
    used_tokens: set[str] = set()
    return_results: list[tuple[ResultData, str, str]] = []

    for subcohort in ordered_subcohorts:
        sub_results = grouped[subcohort]
        sub_meta = all_results.metadata.model_copy(deep=True)
        sub_meta.family_breakdown = _compute_subcohort_family_breakdown(sub_results)
        this_rd = ResultData(
            metadata=sub_meta,
            results=sub_results,
            version=all_results.version,
        )
        generate_summary_stats(this_rd)
        this_rd.metadata.unused_ext_labels = [
            entry for entry in this_rd.metadata.unused_ext_labels if entry.get('sample') in sub_results
        ]

        base_token = _sanitize_cohort_filename(subcohort)
        token = base_token
        suffix_idx = 2
        while token.lower() in used_tokens:
            token = f'{base_token}_{suffix_idx}'
            suffix_idx += 1
        used_tokens.add(token.lower())

        sub_output = str(output_path.parent / f'{output_path.stem}_{token}{output_path.suffix}')
        logger.info(f'Found {len(this_rd.results)} samples in sub-cohort {subcohort!r}')
        return_results.append((this_rd, sub_output, subcohort))

    return return_results


def split_data_into_sub_reports(
    all_results: ResultData,
    external_id_map: dict[str, str],
) -> list[tuple[ResultData, str, str]]:
    """
    Split the data into sub-reports, only if there's a common prefix (e.g. by year)
    Return a list of the ResultData subsets, output base path, and a subset identifier

    Returns:
        tuple: a list of tuples, each containing a ResultData object, the output base path, and a subset identifier
    """
    return_results: list[tuple[ResultData, str, str]] = []

    if prefixes := known_date_prefix_check(all_results, external_id_map=external_id_map):
        for prefix in prefixes:
            this_rd = ResultData(
                metadata=all_results.metadata,
                results={
                    sample: content
                    for sample, content in all_results.results.items()
                    if external_id_map.get(sample, sample).startswith(prefix)
                },
                version=all_results.version,
            )
            logger.info(f'Found {len(this_rd.results)} with prefix {prefix}')
            return_results.append((this_rd, f'subset_{prefix}.html', prefix))
    return return_results


class NoVariantsFoundError(Exception):
    """raise if a report subset contains no data"""


@dataclass
class DataTable:
    """
    Representation of a DataTables table that the Jinja2 templating system renders.
    """

    id: str
    columns: list[str]
    rows: list[Any]
    heading: str = ''
    description: str = ''


def variant_in_forbidden_gene(variant_obj: ReportVariant, forbidden_genes):
    """
    Check if gene id or gene symbol is on forbidden gene list
    """
    for gene_id in variant_obj.gene.split(','):
        if gene_id in forbidden_genes:
            return True

    if isinstance(variant_obj.var_data, (ShortTandemRepeat, StructuralVariant)):
        return False

    # Allow for exclusion by Symbol too
    return any(tx_con['gene'] in forbidden_genes for tx_con in variant_obj.var_data.transcript_consequences)


def _variant_collapse_key(report_variant: ReportVariant) -> tuple[str, ...]:
    """
    Identify a unique (variant, gene) candidate within a sample so multiple MOI hits collapse onto one HTML row.
    Different genes on the same variant/SV, and different variants in a comp-het pair, produce distinct keys.
    """
    var_data = report_variant.var_data
    var_type = var_data.__class__.__name__
    coords = var_data.coordinates.string_format
    if isinstance(var_data, StructuralVariant):
        return (
            var_type,
            coords,
            str(var_data.info.get('svtype', '')),
            str(var_data.info.get('end', '')),
            str(var_data.info.get('svlen', '')),
            report_variant.gene,
        )
    if isinstance(var_data, ShortTandemRepeat):
        locus = var_data.locus or str(var_data.info.get('locus', ''))
        return (var_type, coords, locus, report_variant.gene)
    return (var_type, coords, report_variant.gene)


def collapse_report_variants_by_moi(variants: list[ReportVariant]) -> list[ReportVariant]:
    """
    Collapse multiple ReportVariant entries for the same (variant, gene) with different MOIs into a single display
    entry, preserving first-seen order without mutating the input ReportVariant objects.
    """
    grouped: dict[tuple[str, ...], list[ReportVariant]] = {}
    for report_variant in variants:
        grouped.setdefault(_variant_collapse_key(report_variant), []).append(report_variant)

    collapsed: list[ReportVariant] = []
    for group in grouped.values():
        if len(group) == 1:
            collapsed.append(group[0])
            continue

        merged = group[0].model_copy(deep=True)
        merged.reasons = ', '.join(
            dict.fromkeys(r.strip() for rv in group for r in rv.reasons.split(', ') if r.strip())
        )
        for rv in group[1:]:
            for cat, date in rv.categories.items():
                prev = merged.categories.get(cat)
                if cat not in merged.categories or (date and (not prev or date < prev)):
                    merged.categories[cat] = date
            merged.support_vars |= rv.support_vars
            merged.flags |= rv.flags
            if rv.first_tagged and (not merged.first_tagged or rv.first_tagged < merged.first_tagged):
                merged.first_tagged = rv.first_tagged
            if rv.evidence_last_updated and rv.evidence_last_updated > merged.evidence_last_updated:
                merged.evidence_last_updated = rv.evidence_last_updated
            if rv.date_of_phenotype_match and (
                not merged.date_of_phenotype_match or rv.date_of_phenotype_match > merged.date_of_phenotype_match
            ):
                merged.date_of_phenotype_match = rv.date_of_phenotype_match
            merged.confidence_increase = merged.confidence_increase or rv.confidence_increase
            merged.clinvar_increase = merged.clinvar_increase or rv.clinvar_increase
        collapsed.append(merged)

    return collapsed


class HTMLBuilder:
    """
    Takes the input, makes the output
    """

    def __init__(
        self,
        results_dict: ResultData,
        panelapp_path: str,
        subset_id: str | None = None,
        link_engine: 'LinkEngine | None' = None,
        ext_id_map: dict[str, str] | None = None,
        ext_labels: dict | None = None,
        cohort_map: dict[str, str] | None = None,
        seq_type_map: dict[str, str] | None = None,
    ):
        """
        Args:
            results_dict (ResultData): the results object
            panelapp_path (str): where to read panelapp data from
            subset_id (str, optional): the subset ID to use for this report
            link_engine (LinkEngine, optional): the link engine to generate hyperlinks with
            ext_id_map (dict[str, str], optional): a mapping of sample IDs to external IDs, optional
            ext_labels (dict | None): a nested dictionary of sample IDs, variant identifiers, and labels, or None
            cohort_map (dict[str, str] | None): optional mapping of family IDs to sub-cohort names
            seq_type_map (dict[str, str] | None): optional mapping of family IDs to sequencing types
        """

        if ext_id_map is None:
            logger.info('No External IDs were provided, using Sample names as IDs')

        self.ext_id_map = ext_id_map or {}
        self.cohort_map = cohort_map
        self.seq_type_map = seq_type_map or {}

        # ID to use if this is a subset report
        self.subset_id = subset_id

        # get a hold of the base panel ID we're using
        # this is used to differentiate between new in base and new in other
        self.base_panel: int = config_retrieve(['GeneratePanelData', 'default_panel'])

        self.panelapp: PanelApp = read_json_from_path(panelapp_path, return_model=PanelApp)

        # If it exists, read the forbidden genes as a list
        self.forbidden_genes = set(config_retrieve(['GeneratePanelData', 'forbidden_genes'], []))
        logger.warning(f'There are {len(self.forbidden_genes)} forbidden genes')

        # take the link-generating instance (can be None)
        self.link_engine = link_engine

        # Optionally read in the labels file
        # This file should be a nested dictionary of sample IDs and variant identifiers
        # with a list of corresponding label values, e.g.:
        # ruff: noqa: ERA001
        # {
        #     "sample1": {
        #         "1-123456-A-T": ["label1", "label2"],
        #         "1-123457-A-T": ["label1"]
        #     },
        # }
        self.ext_labels = ext_labels or {}

        self.metadata = results_dict.metadata
        self.panel_names = {panel.name for panel in self.metadata.panels.values()}

        # the evidence date of the run that produced these results - "new"/"updated" are judged against this rather than
        # today, so rebuilding a report later, or HPOFlagging finishing after midnight, doesn't change the outcome
        self.run_date: str = (
            self.metadata.evidence_date or (self.metadata.run_datetime or '')[:10] or get_evidence_date()
        )
        logger.info(f'Judging new and updated candidates against run date {self.run_date}')

        # Process samples and variants
        self.samples: list[Sample] = []

        # boolean to decide whether solved cases are retained in the final HTML
        remove_solved_cases = config_retrieve(['CreateTalosHTML', 'remove_solved_cases'], True)

        for sample, content in results_dict.results.items():
            # skip samples with no variants
            if not content.variants:
                continue

            # configurable, skip solved cases
            if content.metadata.solved and remove_solved_cases:
                logger.debug(f'Skipping {sample} as Solved based on config')
                continue

            self.samples.append(
                Sample(
                    name=sample,
                    metadata=content.metadata,
                    variants=content.variants,
                    ext_labels=self.ext_labels.get(sample, {}),
                    html_builder=self,
                ),
            )
        self.samples.sort(key=lambda x: x.ext_id)
        self.subcohorts: list[str] = sorted(
            {sample.subcohort for sample in self.samples if sample.variants and sample.subcohort},
            key=lambda name: (name == OTHER_COHORT, name.lower()),
        )

    # get_summary_stats has been replaced by summary data in results.metadata

    def read_metadata(self) -> dict[str, pd.DataFrame]:
        """
        parses into a general table and a panel table
        """

        return {
            'Panels': pd.DataFrame(
                {'ID': panel.id, 'Version': panel.version, 'Name': panel.name}
                for panel in self.metadata.panels.values()
            ),
            'Meta': pd.DataFrame(
                {
                    'Data': key.capitalize(),
                    'Value': self.metadata.__getattribute__(key),
                }
                for key in ['run_datetime', 'version']
            ),
            'Families': pd.DataFrame(
                [
                    {'family_size': fam_type, 'tally': fam_count}
                    for fam_type, fam_count in sorted(self.metadata.family_breakdown.items())
                ],
            ),
        }

    def write_html(self, output_filepath: str):
        """
        Uses the results to create the HTML tables
        writes all content to the output path

        Args:
            output_filepath (str): where to write the results to
        """

        # if no variants were found, this can fail with a NoVariantsFoundException error
        # we ignore that here, and catch it in the outer scope
        # (summary_table, zero_cat_samples, unused_ext_labels) = self.get_summary_stats()

        # if these attributes are in the config we'll end up with a more descriptive report title
        dataset = config_retrieve('dataset', None)
        seq_type = config_retrieve('sequencing_type', None)
        if 'long_read' in config_retrieve([]):
            long_read = 'long_read' if config_retrieve('long_read') else 'short-read'
        else:
            long_read = None

        extra_detail = ', '.join(x for x in [self.subset_id, dataset, seq_type, long_read] if x)

        meta_tables_raw = self.read_metadata()
        meta_tables = {
            name: {
                'columns': table.columns.tolist(),
                'rows': table.to_dict(orient='records'),
            }
            for name, table in meta_tables_raw.items()
            if not table.empty
        }

        # ensure Meta (run metadata) appears first and has a descriptive heading
        if 'Meta' in meta_tables:
            meta_tables = {'Run Metadata': meta_tables.pop('Meta')} | meta_tables

        summary_table = None
        zero_cat_samples: list[str] = []
        unused_ext_labels: list[dict] = []

        # Build summary table from metadata.variant_breakdown if present
        if self.metadata.variant_breakdown:
            # convert dict to dataframe with a Category column
            rows = []
            for category, stats in self.metadata.variant_breakdown.items():
                row = {'Category': category} | stats
                rows.append(row)

            summary_df = pd.DataFrame(rows)
            # round mean to 3 decimals if present and rename columns for display
            if 'mean' in summary_df.columns:
                summary_df['mean'] = summary_df['mean'].round(3)
            summary_df = summary_df.rename(
                columns={
                    'total': 'Total',
                    'mean': 'Mean/sample',
                    'max': 'Max/sample',
                    'min': 'Min',
                    'median': 'Median',
                    'mode': 'Mode',
                    'stddev': 'Stddev',
                },
            )

            summary_table = {
                'columns': summary_df.columns.tolist(),
                'rows': summary_df.to_dict(orient='records'),
            }

        # Map samples_with_no_variants to external IDs if available
        if getattr(self.metadata, 'samples_with_no_variants', None):
            zero_cat_samples = [self.ext_id_map.get(sam, sam) for sam in self.metadata.samples_with_no_variants]

        # Prepare unused external labels, including external sample IDs if possible
        if getattr(self.metadata, 'unused_ext_labels', None):
            for entry in self.metadata.unused_ext_labels:
                sam = entry.get('sample')
                entry['sample_ext'] = self.ext_id_map.get(sam, sam) if isinstance(sam, str) else sam
                unused_ext_labels.append(entry)

        config_options = config_retrieve([])
        config_json = json.dumps(config_options, indent=2, sort_keys=True)

        template_context = {
            # 'metadata': self.metadata,
            'index_path': f'../{Path(output_filepath).name}',
            'run_datetime': self.metadata.run_datetime,
            'samples': self.samples,
            'subcohorts': self.subcohorts,
            'report_title': f'Talos Report: {extra_detail}',
            # 'solved': self.solved,
            'type': 'whole_cohort',
            'meta_tables': meta_tables,
            'summary_table': summary_table,
            'zero_categorised_samples': zero_cat_samples,
            'unused_ext_labels': unused_ext_labels,
            'config_json': config_json,
        }

        # write all HTML content to the output file in one go
        env = jinja2.Environment(
            loader=jinja2.FileSystemLoader(JINJA_TEMPLATE_DIR),
            autoescape=True,
            trim_blocks=True,
            keep_trailing_newline=False,
            lstrip_blocks=True,
        )
        env.filters['format_af'] = format_af
        template = env.get_template('index.html.jinja')
        content = template.render(**template_context)
        with open(output_filepath, 'w') as handle:
            handle.writelines(content)

        logger.info(f'Wrote {output_filepath}')


class Sample:
    """
    Sample related logic
    """

    def __init__(
        self,
        name: str,
        metadata,
        variants: list[ReportVariant],
        ext_labels: dict[str, list[str]],
        html_builder: HTMLBuilder,
    ):
        self.metadata = metadata
        self.name = name
        self.family_id = metadata.family_id
        self.subcohort: str | None = (
            html_builder.cohort_map.get(self.family_id, OTHER_COHORT) if html_builder.cohort_map is not None else None
        )
        self.seq_type: str | None = html_builder.seq_type_map.get(self.family_id)
        self.family_members = metadata.members
        self.phenotypes = metadata.phenotypes
        self.ext_id = html_builder.ext_id_map.get(name, name)
        self.panel_details = metadata.panel_details
        self.family_display: dict[str, str] = {}

        for member_id in metadata.members:
            report_ext = f'({ext_labels[member_id]})' if member_id in ext_labels else ''
            self.family_display[member_id] = f'{member_id} {report_ext}'

        # create a url link out to the sample-level data
        if html_builder.link_engine:
            self.sample_link = html_builder.link_engine.generate_sample_link(self) if html_builder.link_engine else None
        else:
            self.sample_link = None

        # Ingest non-forbidden current-run variants, collapsing multiple MOIs for the same (variant, gene)
        filtered_variants = [
            report_variant
            for report_variant in variants
            # the report can contain results found previously but not now, unsure if we want these reported
            if report_variant.found_in_current_run
            and not variant_in_forbidden_gene(report_variant, html_builder.forbidden_genes)
        ]
        self.variants = [
            Variant(
                report_variant,
                self,
                ext_labels.get(report_variant.var_data.coordinates.string_format, []),
                html_builder,
            )
            for report_variant in collapse_report_variants_by_moi(filtered_variants)
        ]

        # Pre-serialize complex nested objects for Jinja2
        self.family_members_json = (
            {member_id: member.model_dump(mode='json') for member_id, member in self.family_members.items()}
            if hasattr(self, 'family_members') and self.family_members
            else {}
        )

        # Pre-serialize phenotypes (HpoTerm objects)
        self.phenotypes_json = (
            [
                phenotype.model_dump(mode='json') if hasattr(phenotype, 'model_dump') else phenotype
                for phenotype in self.phenotypes
            ]
            if hasattr(self, 'phenotypes') and self.phenotypes
            else []
        )

        # Pre-serialize family_display (should be simple dict, but let's be safe)
        self.family_display_json = dict(self.family_display) if hasattr(self, 'family_display') else {}

    def __str__(self):
        return self.name


class LinkEngine:
    """
    Generate links to external resources based on configuration settings
    """

    def __init__(
        self,
        template: str,
        variant_template: str | None = None,
        external: bool = False,
        lookup: str | None = None,
    ):
        """

        Args:
            template (str): mandatory - without this there's no sense generating an instance
            variant_template (str): optional, if there's a string here, we'll try and generate variant-specific links
            external (bool): if True, embed/lookup external IDs in the lookup dictionary. Default is sample.name.
                             This is mostly for a CPG internal use-case, where the seqr lookup and external lookup come
                             from different sources. The Lookup variable makes this redundant.
            lookup (dict): optional, a path to a CSV/TSV/JSON file, used to connect sample ID -> arbitrary ID
        """
        self.template = template
        self.variant_template = variant_template
        self.external = external
        self.lookup = parse_ids_from_file(lookup)

    def get_string_id(self, sample: Sample) -> str | None:
        """Get the string ID for the sample to use in links."""

        key = sample.ext_id if self.external else sample.name

        if self.lookup:
            # bail here instead of generating broken links
            if key not in self.lookup:
                return None

            return self.lookup[key]

        return key

    def generate_sample_link(self, sample: Sample):
        """Generates a sample/family level link using the template."""

        string_id = self.get_string_id(sample)

        # escape here - if we want an ID translated, don't return a hyperlink
        # feels better than returning a broken hyperlink
        if string_id is None:
            return None

        return self.template.format(sample=string_id)

    def generate_variant_link(self, sample: Sample, var_string: str) -> str | None:
        """Generate a Sample & Variant level link using the template."""

        if not self.variant_template:
            return None

        string_id = self.get_string_id(sample)

        # escape here - if we want an ID translated, don't return a hyperlink
        # feels better than returning a broken hyperlink
        if string_id is None:
            return None

        return self.variant_template.format(sample=self.get_string_id(sample), variant=var_string)


class Variant:
    """
    Handle as much of per variant logic as we can here. Hopefully, this is just simple
    data munging and mapping operations.

    Try not to put presentation logic here - keep it in the jinja templates
    """

    def get_var_change(self) -> str:
        """
        Find the variant change for the variant
        - we want to truncate huge small variant InDels (ballooning column width)
           - e.g. LOLOLOLOLOLOLOLOLOLOLOLOLOLOLOLOLO->A -> del 34bp
        - SVs always need to be presented differently
           - e.g INS 4079bp
        """
        if isinstance(self.var_data, SmallVariant):
            if len(self.ref) > MAX_INDEL_LEN or len(self.alt) > MAX_INDEL_LEN:
                ref_len = len(self.ref)
                alt_len = len(self.alt)
                if ref_len > alt_len:
                    return f'del {ref_len - alt_len}bp'
                if ref_len == alt_len:
                    return f'complex delins {ref_len}bp'
                return f'ins {alt_len - ref_len}bp'

            return f'{self.ref}->{self.alt}'
        if isinstance(self.var_data, StructuralVariant):
            info = self.var_data.info
            return f'{info["svtype"]} {info["svlen"]}bp' if 'svlen' in info else info['svtype']

        if isinstance(self.var_data, ShortTandemRepeat):
            locus = self.var_data.locus or self.var_data.info.get('locus')
            repeats = ', '.join(map(str, self.var_data.info['sample_repeats']))
            return f'STR {locus}, Repeats: {repeats}'

        raise ValueError(f'Unknown variant type: {self.var_data.__class__.__name__}')

    def __init__(self, report_variant: ReportVariant, sample: Sample, ext_labels: list, html_builder: HTMLBuilder):  # noqa: PLR0915
        self.var_data = report_variant.var_data
        self.var_type = report_variant.var_data.__class__.__name__
        self.chrom = report_variant.var_data.coordinates.chrom
        self.pos = report_variant.var_data.coordinates.pos
        self.ref = report_variant.var_data.coordinates.ref
        self.alt = report_variant.var_data.coordinates.alt
        self.change = self.get_var_change()
        self.categories = report_variant.categories
        # date-related attributes
        self.first_tagged: str = report_variant.first_tagged
        self.evidence_updated: str = report_variant.evidence_last_updated
        # 'new', 'updated' or 'unchanged', plus the emojis explaining any update
        self.candidate_status, self.new_emojis = self.assign_candidate_status(
            vardata=report_variant,
            run_date=html_builder.run_date,
        )

        self.support_vars = report_variant.support_vars
        flags = set(report_variant.flags)
        proband_call = report_variant.sample_calls.get(report_variant.sample)
        if (
            isinstance(self.var_data, SmallVariant)
            and proband_call is not None
            and proband_call.gq is not None
            and proband_call.gq < MIN_GQ
        ):
            flags.add('Low GQ')
        self.warning_flags: list[tuple[str, str]] = [(flag, FLAG_DESCRIPTIONS.get(flag, '')) for flag in sorted(flags)]
        # these are the panel IDs which are matched based on HPO matching in PanelApp
        self.pheno_matches = {f'{name}({pid})' for pid, name in report_variant.panels.matched.items()}
        # these are the panel IDs we manually applied to this whole cohort
        self.forced_matches = {f'{name}({pid})' for pid, name in report_variant.panels.forced.items()}

        # collect all forced and matched panel IDs
        match_ids = set(report_variant.panels.forced.keys()).union(set(report_variant.panels.matched.keys())) - {
            html_builder.base_panel,
        }

        self.reasons = report_variant.reasons
        self.genotypes = report_variant.genotypes
        # per-family-member AD/DP/GQ/CN (small and structural variants; empty for older results), and the proband's own call
        self.sample_calls = report_variant.sample_calls
        self.proband_call = self.sample_calls.get(report_variant.sample)
        self.ext_labels = ext_labels
        # add the phenotype match date and HPO term id/labels
        self.phenotype_match_date = report_variant.date_of_phenotype_match
        self.phenotype_matches = report_variant.phenotype_labels

        # check if this variant is new in the base panel
        self.new_in_base_panel: bool = False

        # store if this variant is new in any of the other panels
        self.new_panels: set[str] = set()

        # Panel IDs applied to this sample (base panel + HPO-matched + forced)
        applied_panel_ids = match_ids | {html_builder.base_panel}

        self.max_confidence: int = report_variant.max_confidence
        candidate_panel_ids: set[int] = set()
        derived_panel_categories: set[int] = set()

        # List of (gene_id, symbol, panel_confidence_tooltip_html)
        self.genes: list[tuple[str, str, str]] = []
        # OMIM-only genes should not link to a potentially nonexistent PanelApp entity page.
        self.panelapp_linked_genes: set[str] = set()
        # STRs are rated separately to their gene in PanelApp, so use the STR-specific panel confidences
        is_str = isinstance(self.var_data, ShortTandemRepeat)
        for gene_id in report_variant.gene.split(','):
            gene_panelapp_entry: GeneDetail | StrDetail | RegionDetail
            if is_str:
                gene_panelapp_entry = html_builder.panelapp.strs.get(gene_id, StrDetail(symbol=gene_id))
            elif gene_id in html_builder.panelapp.regions:
                gene_panelapp_entry = html_builder.panelapp.regions[gene_id]
                # carried in the variant data, for display in the expanded row details
                self.var_data.info['panelapp_region'] = gene_panelapp_entry.model_dump(mode='json')
                # observed overlap, calculated as in run_sv_filtering
                cnv_start, cnv_end = self.var_data.coordinates.pos, int(self.var_data.info['end'])
                region = gene_panelapp_entry
                overlap = min(cnv_end, region.end) - max(cnv_start, region.start)
                self.var_data.info['panelapp_region'] |= {
                    'region_overlap': round(100 * overlap / max(region.end - region.start, 1), 1),
                    'cnv_overlap': round(100 * overlap / max(cnv_end - cnv_start, 1), 1),
                }
            else:
                gene_panelapp_entry = html_builder.panelapp.genes.get(gene_id, GeneDetail(symbol=gene_id))
            tooltip_parts = []
            has_non_omim_panel = False
            for panel_id, confidence in sorted(gene_panelapp_entry.panel_confidences.items()):
                if panel_id not in applied_panel_ids:
                    continue
                candidate_panel_ids.add(panel_id)
                if confidence > 0:
                    derived_panel_categories.add(confidence)
                panel_name = html_builder.panelapp.metadata.get(panel_id, PanelShort(id=panel_id)).name or str(panel_id)
                tooltip_parts.append(f'{CONFIDENCE_EMOJI.get(confidence, "⚪")} {panel_name}')
                if confidence != OMIM_CONFIDENCE:
                    has_non_omim_panel = True
            # region names double as PanelApp entity names, so the entity link still works
            symbol = (
                gene_panelapp_entry.name
                if isinstance(gene_panelapp_entry, RegionDetail)
                else gene_panelapp_entry.symbol
            )
            self.genes.append((gene_id, symbol, '<br>'.join(tooltip_parts)))
            if has_non_omim_panel:
                self.panelapp_linked_genes.add(gene_id)

            # is this a new gene? STR and region green dates aren't currently parsed from PanelApp activity
            new_panels = gene_panelapp_entry.new if isinstance(gene_panelapp_entry, GeneDetail) else set()

            if html_builder.base_panel in new_panels:
                self.new_in_base_panel = True

            # now draw the rest of the owl
            names = report_variant.panels.matched | report_variant.panels.forced
            self.new_panels.update({f'{names[pid]}({pid})' for pid in new_panels.intersection(match_ids)})

        # New results carry the exact current-run set. Derive it for older JSON files that predate the field.
        self.panel_categories: set[int] = set(report_variant.panel_categories) or derived_panel_categories or {0}
        highest_panelapp = next(
            (category for category in PANELAPP_DISPLAY_PRIORITY if category in self.panel_categories),
            None,
        )
        self.display_confidences = ([highest_panelapp] if highest_panelapp is not None else []) + (
            [OMIM_CONFIDENCE] if OMIM_CONFIDENCE in self.panel_categories else []
        )
        if not self.display_confidences:
            self.display_confidences = [0]
        self.panel_details_json = {
            str(panel_id): html_builder.panelapp.metadata[panel_id].model_dump(mode='json')
            for panel_id in sorted(candidate_panel_ids)
            if panel_id in html_builder.panelapp.metadata
        }

        # Summaries CSQ strings
        if isinstance(self.var_data, SmallVariant):
            (self.mane_csq, self.mane_hgvsps) = self.parse_csq()

        # pull up the highest AlphaMissense score, if present
        am_scores = (
            [
                float(csq['am_pathogenicity'])
                for csq in self.var_data.transcript_consequences
                if csq.get('am_pathogenicity')
            ]
            if isinstance(self.var_data, SmallVariant)
            else []
        )

        self.var_data.info['alpha_missense_max'] = max(am_scores) if am_scores else 'missing'

        # the gnomAD browser's SV ID, used to build the link
        if isinstance(self.var_data, StructuralVariant) and isinstance(
            svid := self.var_data.info.get(GNOMAD_SV_KEY), str
        ):
            self.var_data.info['gnomad_key'] = gnomad_sv_browser_id(svid)

        # get the variant-level hyperlink
        if html_builder.link_engine:
            var_string = str(self.var_data.info.get('var_link'))
            self.var_link = html_builder.link_engine.generate_variant_link(sample, var_string)
        else:
            self.var_link = None

        # Pre-serialize variant data for Jinja2 to avoid complex template logic
        self.var_data_json = self.var_data.model_dump(mode='json') if self.var_data else {}

        # Pre-serialize other potentially complex objects
        self.genotypes_json = dict(self.genotypes) if hasattr(self, 'genotypes') else {}
        self.sample_calls_json = {
            sample_id: call.model_dump(mode='json') for sample_id, call in self.sample_calls.items()
        }
        self.support_vars_json = []
        if hasattr(self, 'support_vars') and self.support_vars:
            for var_string in self.support_vars:
                url = None
                if html_builder.link_engine:
                    url = html_builder.link_engine.generate_variant_link(sample, var_string)

                self.support_vars_json.append(
                    {
                        'var_string': var_string,
                        'url': url,
                    },
                )

        # Pre-serialize transcript consequences
        if hasattr(self.var_data, 'transcript_consequences') and self.var_data.transcript_consequences:
            self.transcript_consequences_json = [
                csq.model_dump(mode='json') if hasattr(csq, 'model_dump') else csq
                for csq in self.var_data.transcript_consequences
            ]
        else:
            self.transcript_consequences_json = []

    def __str__(self) -> str:
        return f'{self.chrom}-{self.pos}-{self.ref}-{self.alt}'

    def parse_csq(self):
        """
        Parse CSQ variant string returning:
            - set of "consequences" from MANE transcripts
            - Set of variant effects in p. nomenclature (or c. if no p. is available)

        condense massive cdna annotations, e.g.
        c.4978-2_4978-1insAGGTAAGCTTAGAAATGAGAAAAGACATGCACTTTTCATGTTAATGAAGTGATCTGGCTTCTCTTTCTA
        """
        mane_consequences = set()
        mane_hgvsps = set()

        for csq in self.var_data.transcript_consequences:
            if 'consequence' not in csq:
                continue

            if csq['mane_id']:
                mane_consequences.update(csq['consequence'].split('&'))
                if aa := csq.get('amino_acid_change'):
                    mane_hgvsps.add(f'{csq["ensp"]}: {aa}')

        # simplify the consequence strings
        mane_consequences = ', '.join(_csq.replace('_variant', '').replace('_', ' ') for _csq in mane_consequences)
        mane_hgvsps = ', '.join(mane_hgvsps)

        return mane_consequences, mane_hgvsps

    @staticmethod
    def assign_candidate_status(vardata: ReportVariant, run_date: str) -> tuple[str, list[tuple[str, str]]]:
        """
        Classify this candidate relative to the run which produced it, and pick the `(emoji, description)` pairs
        explaining any update.

        Returns:
            ('new' | 'updated' | 'unchanged', list of (emoji, description) tuples)
            new: every category was first seen in this run (incl. new samples and runs without history)
            updated: seen before, and one or more emoji reasons apply this run
        """
        if not vardata.categories:
            return 'unchanged', []

        category_dates = vardata.categories.values()

        # a new candidate needs no emojis
        if min(category_dates) >= run_date:
            return 'new', []

        display_emojis: list[tuple[str, str]] = []
        if vardata.confidence_increase:
            display_emojis.append((REASON_EMOJIS['green'], REASON_EMOJI_DESCRIPTIONS['green']))
        if vardata.date_of_phenotype_match and vardata.date_of_phenotype_match >= run_date:
            display_emojis.append((REASON_EMOJIS['pheno'], REASON_EMOJI_DESCRIPTIONS['pheno']))
        if max(category_dates) >= run_date:
            display_emojis.append((REASON_EMOJIS['new'], REASON_EMOJI_DESCRIPTIONS['new']))
        if vardata.clinvar_increase:
            display_emojis.append((REASON_EMOJIS['clinvar'], REASON_EMOJI_DESCRIPTIONS['clinvar']))

        return ('updated' if display_emojis else 'unchanged'), display_emojis


def cli_main():
    logger.info('Running HTML builder')
    parser = ArgumentParser()
    parser.add_argument('--input', help='Path to analysis results', required=True)
    parser.add_argument('--panelapp', help='PanelApp data', required=True)
    parser.add_argument('--output', help='Final HTML filename', required=True)
    parser.add_argument('--ext_ids', help='Optional, Mapping file for external IDs', default=None)
    parser.add_argument('--seqr_ids', help='Optional, Mapping file for Seqr IDs', default=None)
    parser.add_argument('--labels', help='Dict, SampleID: VariantID: [labels], optional', default=None)
    parser.add_argument(
        '--cohort_map',
        help='Optional, Mapping file (TSV/CSV/JSON) of family_id to sub-cohort name for filtering and split reports',
        default=None,
    )
    args = parser.parse_args()
    main(
        results=args.input,
        panelapp=args.panelapp,
        output=args.output,
        ext_id_file=args.ext_ids,
        seqr_id_file=args.seqr_ids,
        external_labels=args.labels,
        cohort_map_file=args.cohort_map,
    )


def main(
    results: str,
    panelapp: str,
    output: str,
    ext_id_file: str | None = None,
    seqr_id_file: str | None = None,
    external_labels: str | None = None,
    cohort_map_file: str | None = None,
):
    """

    Args:
        results (str): path to the MOI-tested results file
        panelapp (str): path to the panelapp data
        output (str): where to write the HTML file
        ext_id_file (str | None): optional, path to a file containing external IDs
        seqr_id_file (str | None): optional, path to a file containing Seqr IDs
        external_labels (str | None): optional, path to a file containing external labels
        cohort_map_file (str | None): optional, path to a family_id -> sub-cohort mapping file
    """

    report_output_dir = Path(output).parent

    results_object = read_json_from_path(results, return_model=ResultData)

    # can be None if absent, or is a lookup of sample ID in VCF ~ an external ID
    external_id_map = parse_ids_from_file(ext_id_file)
    cohort_map, seq_type_map = parse_cohort_map(cohort_map_file)

    labels_file: dict[str, dict] = read_json_from_path(external_labels, {})

    # set up the link builder, or None
    if (link_section := config_retrieve(['CreateTalosHTML', 'hyperlinks'], None)) and seqr_id_file:
        link_builder = LinkEngine(**link_section, lookup=seqr_id_file)
    elif link_section:
        link_builder = LinkEngine(**link_section, lookup=None)
    else:
        link_builder = None

    # we always make this main page - we need a reliable output path to generate analysis entries [CPG]
    html = HTMLBuilder(
        results_dict=results_object,
        panelapp_path=panelapp,
        link_engine=link_builder,
        ext_id_map=external_id_map,
        ext_labels=labels_file,
        cohort_map=cohort_map,
        seq_type_map=seq_type_map,
    )

    # if this fails with a NoVariantsFoundException, there were no variants to present in the whole cohort
    # catch this, but fail gracefully so that the process overall is a success
    try:
        logger.debug(f'Writing whole-cohort categorised variants to {output}')
        html.write_html(output_filepath=output)
    except NoVariantsFoundError:
        logger.warning('No Categorised variants found in this whole cohort')

    # Optionally write one isolated HTML report per sub-cohort when a family -> sub-cohort map is provided
    if cohort_map is not None:
        for data, sub_output, subcohort in split_data_by_cohort_map(results_object, cohort_map, output):
            sub_html = HTMLBuilder(
                results_dict=data,
                panelapp_path=panelapp,
                subset_id=subcohort,
                link_engine=link_builder,
                ext_id_map=external_id_map,
                ext_labels=labels_file,
                seq_type_map=seq_type_map,
            )
            try:
                logger.debug(f'Attempting to create sub-cohort report {subcohort!r} at {sub_output}')
                sub_html.write_html(output_filepath=sub_output)
            except NoVariantsFoundError:
                logger.info(f'No variants in sub-cohort {subcohort!r}, skipping')

    if external_id_map is None or config_retrieve(['CreateTalosHTML', 'split_reports'], False) is False:
        return

    # we only need to do sub-reports if we can delineate by year
    for data, report, prefix in split_data_into_sub_reports(results_object, external_id_map):
        html = HTMLBuilder(
            results_dict=data,
            panelapp_path=panelapp,
            subset_id=prefix,
            link_engine=link_builder,
            ext_id_map=external_id_map,
            ext_labels=labels_file,
            seq_type_map=seq_type_map,
        )
        try:
            output_filepath = join(report_output_dir, report)
            logger.debug(f'Attempting to create {report} at {output_filepath}')
            html.write_html(output_filepath=output_filepath)
        except NoVariantsFoundError:
            logger.info('No variants in that report, skipping')


if __name__ == '__main__':
    cli_main()
