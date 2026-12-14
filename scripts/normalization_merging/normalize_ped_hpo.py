#!/usr/bin/env python3
"""Normalize one family's PED and HPO file for Talos.

Usage:
  normalize_ped_hpo.py --map MAP.tsv --family-id FAM --out-ped OUT.ped --out-hpo OUT.hpo.txt [--ped IN.ped] [--hpo IN.hpo] [--force]

MAP.tsv: two tab-separated columns, original_id and new_id, one row per sample
to keep (blank and # lines are ignored). Output PED rows follow map order.

PED:
  * With --ped:
    - the PED may be tab- or space-separated; blank and # lines are skipped;
      only the first 6 columns are used;
    - each mapped original_id must be in the PED; identical duplicate rows are
      collapsed, conflicting duplicates fail;
    - family is set to FAM; sample, father and mother are renamed through the
      map; a parent not in the map (e.g. no VCF) becomes 0.
  * Without --ped: the map must have exactly one row, written as an affected
    singleton: FAM new_id 0 0 0 2.
  * Sex and phenotype are recoded to 0/1/2 only:
      sex        0 1 2, -9/other/unknown/u -> 0, male/m -> 1, female/f -> 2
      phenotype  0 1 2, -9/unknown -> 0, unaffected -> 1, affected -> 2
    Any other value is an error. Recodes are reported on stderr.
  * Output is tab-separated with no header.

HPO:
  * With --hpo: every HP:nnnnnnn term in the file is extracted (whatever the
    file layout) and written as one line of unique, sorted, comma-separated
    terms. Fails if no term is found.
  * Without --hpo: writes an empty file.

An existing output that differs from the new content is an error unless --force;
an identical output is left alone.
"""
from __future__ import annotations

import argparse
import os
import re
import sys

HPO_RE = re.compile(r"HP:\d{7}")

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


def write_file(path: str, text: str, force: bool = False) -> str:
    """Atomic write; returns 'written' or 'unchanged'."""
    if os.path.exists(path):
        with open(path) as fh:
            if fh.read() == text:
                return "unchanged"
        if not force:
            raise ValueError(f"{path} exists and differs (use --force)")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.partial"
    with open(tmp, "w") as fh:
        fh.write(text)
    os.replace(tmp, path)
    return "written"


def read_map(path: str) -> list[tuple[str, str]]:
    pairs: list[tuple[str, str]] = []
    with open(path) as fh:
        for n, ln in enumerate(fh, 1):
            if not ln.strip() or ln.startswith("#"):
                continue
            fields = ln.rstrip("\n").split("\t")
            if len(fields) != 2 or not fields[0] or not fields[1]:
                raise ValueError(f"{path} line {n}: expected original_id<TAB>new_id")
            pairs.append((fields[0], fields[1]))
    return pairs


def read_ped(path: str) -> dict[str, set[tuple[str, ...]]]:
    """original sample id -> set of 6-tuples."""
    recs: dict[str, set[tuple[str, ...]]] = {}
    with open(path) as fh:
        for n, ln in enumerate(fh, 1):
            if not ln.strip() or ln.startswith("#"):
                continue
            fields = ln.split()
            if len(fields) < 6:
                raise ValueError(f"{path} line {n}: fewer than 6 columns")
            recs.setdefault(fields[1], set()).add(tuple(fields[:6]))
    return recs


def recode(value: str, table: dict[str, str], what: str, sample: str, notes: list[str]) -> str:
    v = table.get(value.lower())
    if v is None:
        raise ValueError(f"{sample}: unrecognized {what} value {value!r}")
    if v != value:
        notes.append(f"{sample}: {what} {value!r} -> {v}")
    return v


def normalize_ped(
    pairs: list[tuple[str, str]],
    family_id: str,
    ped_path: str | None = None,
) -> tuple[list[tuple[str, str, str, str, str, str]], list[str]]:
    """Returns (rows, notes); rows are 6-tuples of strings."""
    if not pairs:
        raise ValueError("empty sample map")
    olds = [o for o, _ in pairs]
    news = [n for _, n in pairs]
    if len(set(olds)) != len(olds) or len(set(news)) != len(news):
        raise ValueError("sample map has duplicate original or new ids")

    notes: list[str] = []
    if ped_path is None:
        if len(pairs) != 1:
            raise ValueError(f"no PED given but the map has {len(pairs)} samples; a singleton needs 1")
        return [(family_id, news[0], "0", "0", "0", "2")], ["no PED: singleton, sex 0, affected 2"]

    ped = read_ped(ped_path)
    rename = dict(pairs)
    rows: list[tuple[str, str, str, str, str, str]] = []
    for old, new in pairs:
        got = ped.get(old)
        if not got:
            raise ValueError(f"{old} not in {ped_path}")
        if len(got) > 1:
            raise ValueError(f"{old} has conflicting PED rows: {sorted(got)}")
        _, _, father, mother, sex, pheno = next(iter(got))
        parents: list[str] = []
        for role, p in (("father", father), ("mother", mother)):
            if p in rename:
                parents.append(rename[p])
            else:
                if p != "0":
                    notes.append(f"{old}: {role} {p} not in map -> 0")
                parents.append("0")
        rows.append((
            family_id,
            new,
            parents[0],
            parents[1],
            recode(sex, SEX, "sex", old, notes),
            recode(pheno, PHENO, "phenotype", old, notes),
        ))
    dropped = sorted(set(ped) - set(olds))
    if dropped:
        notes.append(f"dropped PED samples not in map: {', '.join(dropped)}")
    return rows, notes


def ped_text(rows: list[tuple[str, str, str, str, str, str]]) -> str:
    return "".join("\t".join(r) + "\n" for r in rows)


def hpo_terms(path: str) -> list[str]:
    with open(path) as fh:
        terms = sorted(set(HPO_RE.findall(fh.read())))
    if not terms:
        raise ValueError(f"no HP:nnnnnnn terms in {path}")
    return terms


def normalize_hpo(hpo_path: str | None) -> tuple[str, int, list[str]]:
    """Returns (text, n_terms, notes)."""
    if hpo_path is None:
        return "", 0, ["no HPO given: wrote empty file"]
    terms = hpo_terms(hpo_path)
    return ",".join(terms) + "\n", len(terms), []


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ped", help="Input family PED (optional; omit for affected singleton)")
    ap.add_argument("--hpo", help="Input family HPO file (optional; omit to write empty HPO file)")
    ap.add_argument("--map", required=True, help="TSV of original_id<TAB>new_id, one row per sample to keep")
    ap.add_argument("--family-id", required=True, help="Normalized family ID to write in column 1")
    ap.add_argument("--out-ped", required=True, help="Output normalized 6-column PED path")
    ap.add_argument("--out-hpo", required=True, help="Output normalized HPO path")
    ap.add_argument("--force", action="store_true", help="Overwrite existing outputs that differ")
    a = ap.parse_args()

    try:
        rows, ped_notes = normalize_ped(read_map(a.map), a.family_id, a.ped)
        hpo_str, n_terms, hpo_notes = normalize_hpo(a.hpo)
        ped_status = write_file(a.out_ped, ped_text(rows), a.force)
        hpo_status = write_file(a.out_hpo, hpo_str, a.force)
    except (OSError, ValueError) as e:
        sys.exit(f"ERROR: {e}")

    for note in ped_notes + hpo_notes:
        print(f"note: {note}", file=sys.stderr)
    print(f"{ped_status} {a.out_ped} ({len(rows)} samples)")
    print(f"{hpo_status} {a.out_hpo} ({n_terms} terms)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
