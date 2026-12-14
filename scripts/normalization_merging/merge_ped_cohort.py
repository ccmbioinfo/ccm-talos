#!/usr/bin/env python3
"""Merge per-family normalized PED and HPO files into one Talos-ready cohort PED.

Usage:
  merge_ped_cohort.py --table families.tsv --out cohort.talos.ped [--cohort-map-out OUT.tsv] [--force]

families.tsv: tab-separated with header row, one row per family.
  Required columns: family_id, ped, hpo
  Optional columns: cohort, processed_date (YYYY-MM-DD)
Extra columns (such as snv_vcf, sv_vcf, cnv_vcf) are ignored, so one table can be
shared across all cohort merge scripts.

Rules:
  * Each family PED must be a normalized 6-column PED (valid 0/1/2 sex and
    phenotype, column 1 matching family_id, non-zero parents present in the
    same family). No sample ID or family ID may appear in two families.
  * Each family's HPO terms are attached as column 7 (comma-separated
    HP:nnnnnnn terms) on every affected row (phenotype == 2). Unaffected /
    unknown rows remain 6 columns.
  * A blank hpo cell or an empty HPO file is allowed (affected rows remain 6
    columns and the family is noted in the QC summary). A non-empty HPO file
    with no HP:nnnnnnn terms is an error, as is giving HPO terms for a family
    with no affected rows.
  * If the optional cohort and/or processed_date columns are present and
    populated, a cohort map TSV is also written for Talos:
      family_id<TAB>cohort                      (when only cohort is present)
      family_id<TAB>cohort<TAB>processed_date   (when processed_date is present)
    Non-blank processed_date values are validated as YYYY-MM-DD. Families with
    a blank cohort fall under 'Other' in Talos.

Outputs: OUT (tab-separated, no header), a .qc.txt summary alongside it, and
an optional .cohort_map.tsv when cohort / processed_date columns are used.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import os
import re
import statistics
import sys
from collections import Counter
from pathlib import Path

HPO_RE = re.compile(r"HP:\d{7}")
VALID_CODES = {"0", "1", "2"}


def write_file(path: Path, text: str, force: bool = False) -> str:
    """Atomic write; returns 'written' or 'unchanged'."""
    if path.exists():
        if path.read_text() == text:
            return "unchanged"
        if not force:
            raise ValueError(f"{path} exists and differs (use --force)")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.partial")
    tmp.write_text(text)
    os.replace(tmp, path)
    return "written"


def read_normalized_ped(ped_path: Path, expected_family_id: str) -> list[tuple[str, str, str, str, str, str]]:
    rows: list[tuple[str, str, str, str, str, str]] = []
    seen_in_family: set[str] = set()
    for n, line in enumerate(ped_path.read_text().splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 6:
            raise ValueError(f"{ped_path} line {n}: expected 6 tab-separated columns, got {len(fields)}")
        fam, sample, father, mother, sex, pheno = fields
        if fam != expected_family_id:
            raise ValueError(f"{ped_path} line {n}: family_id {fam!r} does not match table family_id {expected_family_id!r}")
        if not sample:
            raise ValueError(f"{ped_path} line {n}: empty sample_id")
        if sample in seen_in_family:
            raise ValueError(f"{ped_path} line {n}: duplicate sample_id {sample!r}")
        if sex not in VALID_CODES:
            raise ValueError(f"{ped_path} line {n}: invalid sex {sex!r} (expected 0/1/2)")
        if pheno not in VALID_CODES:
            raise ValueError(f"{ped_path} line {n}: invalid phenotype {pheno!r} (expected 0/1/2)")
        seen_in_family.add(sample)
        rows.append((fam, sample, father, mother, sex, pheno))

    if not rows:
        raise ValueError(f"{ped_path}: no sample rows found")

    for _, sample, father, mother, _, _ in rows:
        for role, parent in (("father", father), ("mother", mother)):
            if parent != "0" and parent not in seen_in_family:
                raise ValueError(f"{ped_path}: {sample}'s {role} {parent!r} is not in this family's PED")
    return rows


def read_hpo_terms(hpo_cell: str) -> list[str]:
    hpo_cell = hpo_cell.strip()
    if not hpo_cell:
        return []
    hpo_path = Path(hpo_cell)
    if not hpo_path.is_file():
        raise ValueError(f"HPO file not found: {hpo_path}")
    raw = hpo_path.read_text()
    if not raw.strip():
        return []
    terms = sorted(set(HPO_RE.findall(raw)))
    if not terms:
        raise ValueError(f"{hpo_path}: non-empty HPO file contains no HP:nnnnnnn terms")
    return terms


def validate_iso_date(value: str, family_id: str) -> str:
    try:
        datetime.date.fromisoformat(value)
    except ValueError as exc:
        raise ValueError(f"{family_id}: invalid processed_date {value!r} (expected YYYY-MM-DD)") from exc
    return value


def merge_ped_cohort(
    table_path: Path,
    require_cohort_map: bool = False,
) -> tuple[str, list[str], str | None, int]:
    with table_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = set(reader.fieldnames or [])
        missing = {"family_id", "ped", "hpo"} - fieldnames
        if missing:
            raise ValueError(f"{table_path}: missing columns {sorted(missing)}")
        has_cohort_col = "cohort" in fieldnames
        has_date_col = "processed_date" in fieldnames
        if require_cohort_map and not (has_cohort_col or has_date_col):
            raise ValueError(
                f"{table_path}: --cohort-map-out requested but missing 'cohort' / 'processed_date' columns"
            )
        table_rows = list(reader)

    if not table_rows:
        raise ValueError(f"{table_path}: no family rows found")

    seen_families: set[str] = set()
    seen_samples: dict[str, str] = {}
    out_lines: list[str] = []
    cohort_map_rows: list[tuple[str, ...]] = []

    total_samples = 0
    total_affected = 0
    total_unaffected = 0
    total_unknown_pheno = 0
    hpo_counts: list[int] = []
    families_without_hpo: list[str] = []
    cohort_counts: Counter[str] = Counter()
    families_without_cohort = 0
    dates_seen: list[str] = []
    families_without_date = 0

    for row_num, row in enumerate(table_rows, 2):
        fam = (row["family_id"] or "").strip()
        ped_cell = (row["ped"] or "").strip()
        hpo_cell = (row["hpo"] or "").strip()

        if not fam:
            raise ValueError(f"{table_path} line {row_num}: empty family_id")
        if fam in seen_families:
            raise ValueError(f"{table_path} line {row_num}: duplicate family_id {fam!r}")
        seen_families.add(fam)

        if not ped_cell:
            raise ValueError(f"{fam}: missing ped path")
        ped_path = Path(ped_cell)
        if not ped_path.is_file():
            raise ValueError(f"{fam}: PED file not found: {ped_path}")

        ped_rows = read_normalized_ped(ped_path, fam)
        terms = read_hpo_terms(hpo_cell)
        hpo_str = ",".join(terms)

        affected_in_fam = sum(1 for r in ped_rows if r[5] == "2")
        if terms and affected_in_fam == 0:
            raise ValueError(f"{fam}: HPO file has {len(terms)} terms but PED has no affected (phenotype=2) samples")

        if terms:
            hpo_counts.append(len(terms))
        else:
            families_without_hpo.append(fam)

        cohort_val = (row["cohort"] or "").strip() if has_cohort_col else ""
        date_val = (row["processed_date"] or "").strip() if has_date_col else ""
        if has_cohort_col:
            if cohort_val:
                cohort_counts[cohort_val] += 1
            else:
                families_without_cohort += 1
        if has_date_col:
            if date_val:
                date_val = validate_iso_date(date_val, fam)
                dates_seen.append(date_val)
            else:
                families_without_date += 1

        if (has_cohort_col or has_date_col) and (cohort_val or date_val):
            if has_date_col:
                cohort_map_rows.append((fam, cohort_val, date_val))
            else:
                cohort_map_rows.append((fam, cohort_val))

        for r in ped_rows:
            sample = r[1]
            if sample in seen_samples:
                raise ValueError(f"sample {sample!r} is in both {seen_samples[sample]!r} and {fam!r}")
            seen_samples[sample] = fam
            total_samples += 1
            if r[5] == "2":
                total_affected += 1
                if hpo_str:
                    out_lines.append("\t".join((*r, hpo_str)) + "\n")
                else:
                    out_lines.append("\t".join(r) + "\n")
            else:
                if r[5] == "1":
                    total_unaffected += 1
                else:
                    total_unknown_pheno += 1
                out_lines.append("\t".join(r) + "\n")

    qc = [
        f"families: {len(seen_families)}",
        f"samples: {total_samples} (affected: {total_affected}, unaffected: {total_unaffected}, unknown: {total_unknown_pheno})",
        f"families with HPO: {len(hpo_counts)}, without HPO: {len(families_without_hpo)}",
    ]
    if hpo_counts:
        qc.append(
            f"HPO terms per family (non-empty): min={min(hpo_counts)}, "
            f"median={statistics.median(hpo_counts):g}, max={max(hpo_counts)}, total={sum(hpo_counts)}"
        )
    if families_without_hpo:
        qc.append("families without HPO: " + ", ".join(families_without_hpo))
    if has_cohort_col:
        parts = [f"{k}={v}" for k, v in sorted(cohort_counts.items())]
        if families_without_cohort:
            parts.append(f"unmapped={families_without_cohort}")
        qc.append("cohorts: " + (", ".join(parts) if parts else "none"))
    if has_date_col:
        if dates_seen:
            qc.append(
                f"processed_date: {len(dates_seen)} families ({min(dates_seen)} to {max(dates_seen)}), "
                f"missing={families_without_date}"
            )
        else:
            qc.append(f"processed_date: 0 families, missing={families_without_date}")

    cohort_map_text: str | None = None
    if (has_cohort_col or has_date_col) and (cohort_map_rows or require_cohort_map):
        header = ("family_id", "cohort", "processed_date") if has_date_col else ("family_id", "cohort")
        lines = ["\t".join(header) + "\n"]
        lines.extend("\t".join(r) + "\n" for r in cohort_map_rows)
        cohort_map_text = "".join(lines)

    return "".join(out_lines), qc, cohort_map_text, len(cohort_map_rows)


def sidecar_base(out: Path) -> str:
    if out.name.endswith(".talos.ped"):
        return out.name[: -len(".talos.ped")]
    if out.name.endswith(".ped"):
        return out.name[: -len(".ped")]
    return out.name


def qc_path_for(out: Path) -> Path:
    if out.name.endswith(".ped"):
        return out.with_name(out.name[:-4] + ".qc.txt")
    return Path(f"{out}.qc.txt")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, type=Path, help="families.tsv with columns family_id, ped, hpo")
    ap.add_argument("--out", required=True, type=Path, help="Output Talos cohort PED path")
    ap.add_argument(
        "--cohort-map-out",
        type=Path,
        help="Optional output path for cohort map TSV (default: <base>.cohort_map.tsv when 'cohort' or 'processed_date' is populated)",
    )
    ap.add_argument("--force", action="store_true", help="Overwrite existing output if it differs")
    a = ap.parse_args()

    try:
        text, qc, cohort_map_text, n_mapped = merge_ped_cohort(
            a.table,
            require_cohort_map=a.cohort_map_out is not None,
        )
        status = write_file(a.out, text, a.force)
        cohort_status: tuple[str, Path] | None = None
        if cohort_map_text is not None:
            cohort_path = a.cohort_map_out or a.out.with_name(f"{sidecar_base(a.out)}.cohort_map.tsv")
            c_status = write_file(cohort_path, cohort_map_text, a.force)
            cohort_status = (c_status, cohort_path)

        qc_file = qc_path_for(a.out)
        write_file(qc_file, "\n".join(qc) + "\n", force=True)
    except (OSError, ValueError) as e:
        sys.exit(f"ERROR: {e}")

    print("\n".join(qc))
    print(f"{status} {a.out}")
    if cohort_status is not None:
        print(f"{cohort_status[0]} {cohort_status[1]} ({n_mapped} families)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
