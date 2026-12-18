#!/usr/bin/env python3
# Merge per-family normalised PED and HPO files into one Talos-ready cohort PED. See README.md.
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

# an HPO term anywhere in a family's HPO file (normalize_ped_hpo.py writes one comma-separated line)
HPO_RE = re.compile(r"HP:\d{7}")
# the only PED sex / phenotype codes Talos reads; normalize_ped_hpo.py has already recoded everything else
VALID_CODES = {"0", "1", "2"}
# allowed values for the optional seq_type column in families.tsv / cohort_map.tsv
VALID_SEQ_TYPES = ("LR", "SR", "SR_hg19_liftover", "SR_WES_hg19_liftover")


def write_file(path: Path, text: str, force: bool) -> str:
    """Atomic write. Returns "unchanged" if the file already holds this text, else "written"; a different existing
    file is only replaced with --force."""
    # an identical existing file is left alone, so a re-run is harmless; a different one is kept unless --force
    if path.exists():
        if path.read_text() == text:
            return "unchanged"
        if not force:
            sys.exit(f"{path} exists and differs (use --force)")
    # write to a temporary name next to the output, then rename: an interrupted run never leaves a half-written file
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.partial")
    tmp.write_text(text)
    os.replace(tmp, path)
    return "written"


def read_normalized_ped(ped: Path, family_id: str) -> list[tuple[str, ...]]:
    """The family's PED rows; fails unless it is a normalised 6-column PED of this family."""
    # a normalize_ped_hpo.py output: exactly 6 tab-separated columns, column 1 the table's family_id, 0/1/2 codes. The
    # checks catch a PED that was not normalised, or a table row pointing at another family's PED
    rows, samples = [], set()
    for n, line in enumerate(ped.read_text().splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 6:
            sys.exit(f"{ped} line {n}: expected 6 tab-separated columns, got {len(fields)}")
        fam, sample, father, mother, sex, pheno = fields
        if fam != family_id:
            sys.exit(f"{ped} line {n}: family_id {fam!r} does not match table family_id {family_id!r}")
        if not sample:
            sys.exit(f"{ped} line {n}: empty sample_id")
        if sample in samples:
            sys.exit(f"{ped} line {n}: duplicate sample_id {sample!r}")
        if sex not in VALID_CODES:
            sys.exit(f"{ped} line {n}: invalid sex {sex!r} (expected 0/1/2)")
        if pheno not in VALID_CODES:
            sys.exit(f"{ped} line {n}: invalid phenotype {pheno!r} (expected 0/1/2)")
        samples.add(sample)
        rows.append(tuple(fields))
    if not rows:
        sys.exit(f"{ped}: no sample rows found")
    # a non-zero parent must be another sample of the same family
    for _, sample, father, mother, _, _ in rows:
        for role, parent in (("father", father), ("mother", mother)):
            if parent != "0" and parent not in samples:
                sys.exit(f"{ped}: {sample}'s {role} {parent!r} is not in this family's PED")
    return rows


def read_hpo_terms(cell: str) -> list[str]:
    """Sorted unique HP terms; none for a blank cell or an empty file."""
    # a family may have no HPO (blank cell, or the empty file normalize_ped_hpo.py writes without --hpo); a non-empty
    # file without any HP term is an error, as it is probably not an HPO file
    if not cell:
        return []
    hpo = Path(cell)
    if not hpo.is_file():
        sys.exit(f"HPO file not found: {hpo}")
    text = hpo.read_text()
    if not text.strip():
        return []
    terms = sorted(set(HPO_RE.findall(text)))
    if not terms:
        sys.exit(f"{hpo}: non-empty HPO file contains no HP:nnnnnnn terms")
    return terms


def check_date(value: str, family_id: str) -> str:
    """value, if it is a YYYY-MM-DD date."""
    try:
        datetime.date.fromisoformat(value)
    except ValueError:
        sys.exit(f"{family_id}: invalid processed_date {value!r} (expected YYYY-MM-DD)")
    return value


def check_seq_type(value: str, family_id: str) -> str:
    """value, if it is one of VALID_SEQ_TYPES."""
    if value not in VALID_SEQ_TYPES:
        sys.exit(f"{family_id}: invalid seq_type {value!r} (expected {', '.join(VALID_SEQ_TYPES)})")
    return value


def merge_families(table: Path, require_cohort_map: bool) -> tuple[str, list[str], str | None, int]:
    """Cohort PED text, QC lines, cohort map text (None if not written) and the number of mapped families."""
    # families.tsv: tab-separated with a header row. family_id, ped and hpo are required; cohort, processed_date and
    # seq_type are optional and only feed the cohort map; other columns (snv_vcf, sv_vcf, cnv_vcf) are ignored, so the
    # same table serves all three merge scripts
    with table.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = set(reader.fieldnames or [])
        rows = list(reader)
    missing = {"family_id", "ped", "hpo"} - columns
    if missing:
        sys.exit(f"{table}: missing columns {sorted(missing)}")
    has_cohort = "cohort" in columns
    has_date = "processed_date" in columns
    has_seq_type = "seq_type" in columns
    has_map_cols = has_cohort or has_date or has_seq_type
    if require_cohort_map and not has_map_cols:
        sys.exit(f"{table}: --cohort-map-out requested but missing 'cohort' / 'processed_date' / 'seq_type' columns")
    if not rows:
        sys.exit(f"{table}: no family rows found")

    # family and sample IDs must be unique across the cohort (Talos keys everything on them); the counters below
    # are only for the QC summary
    families, sample_family = set(), {}
    out_lines, map_rows = [], []
    n_affected = n_unaffected = n_unknown = 0
    hpo_counts, without_hpo = [], []
    cohort_counts, without_cohort = Counter(), 0
    dates, without_date = [], 0
    seq_type_counts, without_seq_type = Counter(), 0
    for line_number, row in enumerate(rows, 2):
        fam = (row["family_id"] or "").strip()
        ped_cell = (row["ped"] or "").strip()
        if not fam:
            sys.exit(f"{table} line {line_number}: empty family_id")
        if fam in families:
            sys.exit(f"{table} line {line_number}: duplicate family_id {fam!r}")
        families.add(fam)
        if not ped_cell:
            sys.exit(f"{fam}: missing ped path")
        if not Path(ped_cell).is_file():
            sys.exit(f"{fam}: PED file not found: {ped_cell}")

        ped_rows = read_normalized_ped(Path(ped_cell), fam)
        terms = read_hpo_terms((row["hpo"] or "").strip())
        # HPO terms describe the affected samples, so a family with terms needs one
        if terms and not any(r[5] == "2" for r in ped_rows):
            sys.exit(f"{fam}: HPO file has {len(terms)} terms but PED has no affected (phenotype=2) samples")
        if terms:
            hpo_counts.append(len(terms))
        else:
            without_hpo.append(fam)

        # cohort map row: family, cohort (blank -> Talos groups it under 'Other'), plus processed_date / seq_type when
        # those columns exist; a family with none of those values gets no row
        cohort = (row["cohort"] or "").strip() if has_cohort else ""
        date = (row["processed_date"] or "").strip() if has_date else ""
        seq_type = (row["seq_type"] or "").strip() if has_seq_type else ""
        if has_cohort:
            if cohort:
                cohort_counts[cohort] += 1
            else:
                without_cohort += 1
        if has_date:
            if date:
                dates.append(check_date(date, fam))
            else:
                without_date += 1
        if has_seq_type:
            if seq_type:
                seq_type_counts[check_seq_type(seq_type, fam)] += 1
            else:
                without_seq_type += 1
        if has_map_cols and (cohort or date or seq_type):
            map_row = [fam, cohort]
            if has_date:
                map_row.append(date)
            if has_seq_type:
                map_row.append(seq_type)
            map_rows.append(tuple(map_row))

        # cohort PED rows: the family's HPO terms as column 7 on affected rows only (Talos reads the phenotype of
        # affected samples from there); unaffected and unknown rows stay 6 columns
        for r in ped_rows:
            if r[1] in sample_family:
                sys.exit(f"sample {r[1]!r} is in both {sample_family[r[1]]!r} and {fam!r}")
            sample_family[r[1]] = fam
            if r[5] == "2":
                n_affected += 1
                out_lines.append("\t".join(r + ((",".join(terms),) if terms else ())) + "\n")
            else:
                if r[5] == "1":
                    n_unaffected += 1
                else:
                    n_unknown += 1
                out_lines.append("\t".join(r) + "\n")

    # QC summary: counts of samples by phenotype, HPO terms per family, cohorts, processed_date range, seq_type counts
    qc = [f"families: {len(families)}",
          f"samples: {len(sample_family)} (affected: {n_affected}, unaffected: {n_unaffected}, unknown: {n_unknown})",
          f"families with HPO: {len(hpo_counts)}, without HPO: {len(without_hpo)}"]
    if hpo_counts:
        qc.append(f"HPO terms per family (non-empty): min={min(hpo_counts)}, "
                  f"median={statistics.median(hpo_counts):g}, max={max(hpo_counts)}, total={sum(hpo_counts)}")
    if without_hpo:
        qc.append("families without HPO: " + ", ".join(without_hpo))
    if has_cohort:
        parts = [f"{k}={v}" for k, v in sorted(cohort_counts.items())]
        if without_cohort:
            parts.append(f"unmapped={without_cohort}")
        qc.append("cohorts: " + (", ".join(parts) if parts else "none"))
    if has_date:
        if dates:
            qc.append(f"processed_date: {len(dates)} families ({min(dates)} to {max(dates)}), missing={without_date}")
        else:
            qc.append(f"processed_date: 0 families, missing={without_date}")
    if has_seq_type:
        parts = [f"{k}={v}" for k, v in sorted(seq_type_counts.items())]
        if without_seq_type:
            parts.append(f"missing={without_seq_type}")
        qc.append("seq_type: " + (", ".join(parts) if parts else "none"))

    # the cohort map (header + one row per mapped family) is written when the table has a cohort, processed_date or
    # seq_type column with at least one value, or when --cohort-map-out asks for it
    map_text = None
    if has_map_cols and (map_rows or require_cohort_map):
        header = ["family_id", "cohort"]
        if has_date:
            header.append("processed_date")
        if has_seq_type:
            header.append("seq_type")
        map_text = "".join("\t".join(r) + "\n" for r in [tuple(header)] + map_rows)
    return "".join(out_lines), qc, map_text, len(map_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge per-family normalised PED and HPO files into one cohort PED.")
    parser.add_argument("--table", required=True, type=Path, help="families.tsv with columns family_id, ped, hpo")
    parser.add_argument("--out", required=True, type=Path, help="Output Talos cohort PED path")
    parser.add_argument("--cohort-map-out", type=Path,
                        help="Optional output path for cohort map TSV (default: <base>.cohort_map.tsv when 'cohort', "
                             "'processed_date', or 'seq_type' is populated)")
    parser.add_argument("--force", action="store_true", help="Overwrite existing output if it differs")
    args = parser.parse_args()

    if not args.table.exists():
        sys.exit(f"input not found: {args.table}")

    # read and check every family before writing anything
    text, qc, map_text, n_mapped = merge_families(args.table, require_cohort_map=args.cohort_map_out is not None)

    # cohort PED (no header), then the cohort map next to it (<base>.cohort_map.tsv unless --cohort-map-out)
    status = write_file(args.out, text, args.force)
    if map_text is not None:
        base = args.out.name
        for suffix in (".talos.ped", ".ped"):
            if base.endswith(suffix):
                base = base[: -len(suffix)]
                break
        map_path = args.cohort_map_out or args.out.with_name(f"{base}.cohort_map.tsv")
        map_status = write_file(map_path, map_text, args.force)
    # QC summary next to the PED (<out minus .ped>.qc.txt), always rewritten
    qc_path = args.out.with_name(args.out.name[:-4] + ".qc.txt") if args.out.name.endswith(".ped") \
        else Path(f"{args.out}.qc.txt")
    write_file(qc_path, "\n".join(qc) + "\n", force=True)

    print("\n".join(qc))
    print(f"{status} {args.out}")
    if map_text is not None:
        print(f"{map_status} {map_path} ({n_mapped} families)")


if __name__ == "__main__":
    main()
