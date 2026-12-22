#!/usr/bin/env python3
"""Create per-month PEDs, input TSVs, _annotated symlinks, and months.txt for historical runs."""
from __future__ import annotations

import argparse
import csv
import datetime
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path


def vcf_samples(path: Path) -> set[str]:
    """Read sample IDs from a plain or bgzipped/gzipped VCF #CHROM header line."""
    with path.open("rb") as raw:
        is_gz = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if is_gz else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#CHROM\t"):
                return set(line.rstrip("\n").split("\t")[9:])
    return set()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input-tsv", required=True, type=Path)
    p.add_argument("--annotated-dir", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--cohort-map", type=Path, help="Defaults to cohort_map in --input-tsv")
    p.add_argument("--current-month", default=datetime.date.today().strftime("%Y-%m"))
    args = p.parse_args()

    if not args.annotated_dir.is_dir():
        sys.exit(f"Annotated directory not found: {args.annotated_dir}")

    with args.input_tsv.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = [r for r in reader if any((v or "").strip() for v in r.values())]
    if len(rows) != 1:
        sys.exit(f"{args.input_tsv}: expected 1 cohort row, found {len(rows)}")
    row = rows[0]
    cohort = row["cohort"].strip()
    ped_path = Path(row["pedigree"].strip())
    cohort_map = args.cohort_map or Path((row.get("cohort_map") or "").strip())
    sv_path_str = (row.get("sv") or row.get("sv_annotated") or "").strip()
    sv_samples = vcf_samples(Path(sv_path_str)) if sv_path_str else set()

    # Group families by processed_date month (YYYY-MM), skipping missing and current/future months
    months: dict[str, list[str]] = defaultdict(list)
    skipped_missing = skipped_current = 0
    raw_lines = [line for line in cohort_map.read_text().splitlines() if line.strip()]
    delim = "\t" if "\t" in raw_lines[0] else ","
    for r in csv.DictReader(raw_lines, delimiter=delim):
        fam, date_str = (r["family_id"] or "").strip(), (r["processed_date"] or "").strip()
        if not date_str:
            skipped_missing += 1
            continue
        month = datetime.date.fromisoformat(date_str).strftime("%Y-%m")
        if month >= args.current_month:
            skipped_current += 1
            continue
        months[month].append(fam)

    ped_by_fam: dict[str, list[str]] = defaultdict(list)
    for line in ped_path.read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            ped_by_fam[line.split("\t", 1)[0]].append(line)

    annotated_target = args.annotated_dir.resolve()
    args.outdir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    for month in sorted(months):
        missing = [fam for fam in months[month] if fam not in ped_by_fam]
        if missing:
            sys.exit(f"{month}: families missing from {ped_path}: {', '.join(missing)}")
        ped_lines = [line for fam in months[month] for line in ped_by_fam[fam]]
        if not any(line.split("\t")[5] == "2" for line in ped_lines):
            continue

        mdir = args.outdir / month
        mdir.mkdir(parents=True, exist_ok=True)
        mped = (mdir / f"{cohort}.ped").resolve()
        mped.write_text("\n".join(ped_lines) + "\n")

        mrow = {**row, "pedigree": str(mped)}
        for col in ("history", "cohort_map"):
            if col in mrow:
                mrow[col] = ""
        if sv_path_str and not ({line.split("\t")[1] for line in ped_lines} & sv_samples):
            for col in ("sv", "sv_annotated"):
                if col in mrow:
                    mrow[col] = ""
        with (mdir / "talos_input.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerow(mrow)

        link = mdir / f"{cohort}_annotated"
        if link.is_symlink():
            link.unlink()
        os.symlink(annotated_target, link)
        written.append(month)

    (args.outdir / "months.txt").write_text("\n".join(written) + "\n")
    print(f"Prepared {len(written)} month(s) (skipped: {skipped_missing} missing, {skipped_current} >= {args.current_month})")


if __name__ == "__main__":
    main()
