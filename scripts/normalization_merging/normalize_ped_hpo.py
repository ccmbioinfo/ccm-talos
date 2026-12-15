#!/usr/bin/env python3
# Normalise one family's PED and HPO file for Talos. See README.md.
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

# an HPO term anywhere in the input HPO file, whatever its layout (one per line, a TSV column, comma-separated, ...)
HPO_RE = re.compile(r"HP:\d{7}")
# PED sex / phenotype spellings recoded to the 0/1/2 codes Talos reads (keys lower-case); any other value fails rather
# than being guessed. Sex: 0 unknown, 1 male, 2 female. Phenotype: 0 unknown, 1 unaffected, 2 affected
SEX = {
    "0": "0", "1": "1", "2": "2",
    "-9": "0", "other": "0", "unknown": "0", "u": "0",
    "male": "1", "m": "1",
    "female": "2", "f": "2",
}
PHENO = {
    "0": "0", "1": "1", "2": "2",
    "-9": "0", "unknown": "0",
    "unaffected": "1",
    "affected": "2",
}


def write_file(path: Path, text: str, force: bool) -> str:
    """Atomic write. Returns "unchanged" if the file already holds this text, else "written"; a different existing
    file is only replaced with --force."""
    # an identical existing file is left alone, so re-running a family is harmless; a different one is kept unless
    # --force, so a hand-edited or older output is never replaced by accident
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


def read_map(path: str) -> list[tuple[str, str]]:
    """(original_id, new_id) pairs in file order; blank and # lines skipped."""
    pairs = []
    for n, line in enumerate(Path(path).read_text().split("\n"), 1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 2 or not fields[0] or not fields[1]:
            sys.exit(f"{path} line {n}: expected original_id<TAB>new_id")
        pairs.append((fields[0], fields[1]))
    return pairs


def read_ped(path: str) -> dict[str, set[tuple[str, ...]]]:
    """Original sample ID -> its PED rows (first 6 columns; tab or space separated, blank and # lines skipped)."""
    rows: dict[str, set[tuple[str, ...]]] = {}
    for n, line in enumerate(Path(path).read_text().split("\n"), 1):
        if not line.strip() or line.startswith("#"):
            continue
        # tab- or space-separated; only the 6 standard PED columns are used, any further columns are ignored
        fields = line.split()
        if len(fields) < 6:
            sys.exit(f"{path} line {n}: fewer than 6 columns")
        # keyed by sample ID (column 2); a set, so a row repeated identically counts once
        rows.setdefault(fields[1], set()).add(tuple(fields[:6]))
    return rows


def recode(value: str, table: dict[str, str], what: str, sample: str, notes: list[str]) -> str:
    """value as a 0/1/2 code from table (case-insensitive); every changed value is noted."""
    code = table.get(value.lower())
    if code is None:
        sys.exit(f"{sample}: unrecognized {what} value {value!r}")
    if code != value:
        notes.append(f"{sample}: {what} {value!r} -> {code}")
    return code


def normalize_ped(pairs: list[tuple[str, str]], family_id: str,
                  ped: str | None) -> tuple[list[tuple[str, ...]], list[str]]:
    """The family's normalised PED rows (in map order) and notes on what was changed."""
    # the map lists the samples to keep (the VCF samples) and their new IDs, so both sides must be unique
    if not pairs:
        sys.exit("empty sample map")
    olds = [old for old, _ in pairs]
    news = [new for _, new in pairs]
    if len(set(olds)) != len(olds) or len(set(news)) != len(news):
        sys.exit("sample map has duplicate original or new ids")

    # no PED: the one mapped sample is an affected singleton of unknown sex (no relationships to take from anywhere)
    if ped is None:
        if len(pairs) != 1:
            sys.exit(f"no PED given but the map has {len(pairs)} samples; a singleton needs 1")
        return [(family_id, news[0], "0", "0", "0", "2")], ["no PED: singleton, sex 0, affected 2"]

    ped_rows = read_ped(ped)
    rename = dict(pairs)
    rows, notes = [], []
    for old, new in pairs:
        # each mapped sample must have one PED row (identical duplicates count as one)
        found = ped_rows.get(old)
        if not found:
            sys.exit(f"{old} not in {ped}")
        if len(found) > 1:
            sys.exit(f"{old} has conflicting PED rows: {sorted(found)}")
        _, _, father, mother, sex, pheno = next(iter(found))
        # rename the parents; a parent not in the map (e.g. a relative without a VCF) becomes 0, as a PED parent must be
        # another sample of the family and Talos only knows the samples in the VCF
        parents = []
        for role, parent in (("father", father), ("mother", mother)):
            if parent in rename:
                parents.append(rename[parent])
            else:
                if parent != "0":
                    notes.append(f"{old}: {role} {parent} not in map -> 0")
                parents.append("0")
        # family column set to the new family ID; sex and phenotype recoded to 0/1/2
        rows.append((family_id, new, parents[0], parents[1],
                     recode(sex, SEX, "sex", old, notes), recode(pheno, PHENO, "phenotype", old, notes)))
    # PED samples not in the map (relatives without a VCF) are left out of the output
    dropped = sorted(set(ped_rows) - set(olds))
    if dropped:
        notes.append(f"dropped PED samples not in map: {', '.join(dropped)}")
    return rows, notes


def normalize_hpo(hpo: str | None) -> tuple[str, int, list[str]]:
    """One line of unique, sorted, comma-separated HP terms (any file layout), the term count, and notes."""
    # no HPO file: an empty output, which merge_ped_cohort.py accepts (the family's affected rows get no terms)
    if hpo is None:
        return "", 0, ["no HPO given: wrote empty file"]
    # unique and sorted, so the same input always gives the same line (and re-runs find the output unchanged)
    terms = sorted(set(HPO_RE.findall(Path(hpo).read_text())))
    if not terms:
        sys.exit(f"no HP:nnnnnnn terms in {hpo}")
    return ",".join(terms) + "\n", len(terms), []


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalise one family's PED and HPO file for Talos.")
    parser.add_argument("--map", required=True, help="TSV of original_id<TAB>new_id, one row per sample to keep")
    parser.add_argument("--family-id", required=True, help="Normalized family ID to write in column 1")
    parser.add_argument("--out-ped", required=True, help="Output normalized 6-column PED path")
    parser.add_argument("--out-hpo", required=True, help="Output normalized HPO path")
    parser.add_argument("--ped", help="Input family PED (optional; omit for affected singleton)")
    parser.add_argument("--hpo", help="Input family HPO file (optional; omit to write empty HPO file)")
    parser.add_argument("--force", action="store_true", help="Overwrite existing outputs that differ")
    args = parser.parse_args()

    for path in (args.map, args.ped, args.hpo):
        if path is not None and not Path(path).exists():
            sys.exit(f"input not found: {path}")

    # build both outputs before writing either, so a failure (e.g. an HPO file without terms) never leaves a new PED
    # next to an old HPO file
    rows, ped_notes = normalize_ped(read_map(args.map), args.family_id, args.ped)
    hpo_text, n_terms, hpo_notes = normalize_hpo(args.hpo)

    # write the PED (6 tab-separated columns, no header), then the HPO line
    ped_status = write_file(Path(args.out_ped), "".join("\t".join(r) + "\n" for r in rows), args.force)
    hpo_status = write_file(Path(args.out_hpo), hpo_text, args.force)

    # notes (recodes, parents set to 0, dropped relatives, singleton) go to stderr, the written files to stdout
    for note in ped_notes + hpo_notes:
        print(f"note: {note}", file=sys.stderr)
    print(f"{ped_status} {args.out_ped} ({len(rows)} samples)")
    print(f"{hpo_status} {args.out_hpo} ({n_terms} terms)")


if __name__ == "__main__":
    main()
