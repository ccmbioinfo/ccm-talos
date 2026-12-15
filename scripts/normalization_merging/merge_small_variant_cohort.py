#!/usr/bin/env python3
# Merge per-family normalised small-variant VCFs into one cohort VCF. See README.md.
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# the FORMAT fields Talos reads; everything else is dropped before merging (see trim)
KEEP_FORMAT = ["GT", "AD", "DP", "GQ", "PS", "PGT", "PID"]


def run(cmd: list) -> str:
    return subprocess.run([str(c) for c in cmd], check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout


def count_records(vcf: Path) -> int:
    """Record count from the index; counted by reading the file if there is no index, or if the index reports 0
    (older .tbi files without record stats report 0 instead of failing)."""
    try:
        n = int(run(["bcftools", "index", "-n", str(vcf)]).strip())
        if n > 0:
            return n
    except (subprocess.CalledProcessError, ValueError):
        pass
    return sum(1 for _ in run(["bcftools", "view", "-H", str(vcf)]).splitlines())


def trim(vcf: str, out: Path) -> Path:
    """Drop every INFO field (-x INFO) and every FORMAT field not in KEEP_FORMAT (-x ^FORMAT/...)."""
    keep = ",".join(f"FORMAT/{f}" for f in KEEP_FORMAT)
    # keep only the fields Talos reads: fields that callers define differently make the merged header clash (e.g. the
    # same tag declared with a different Number or Type by DRAGEN and DeepVariant), and one family's INFO values say
    # nothing about the other families' samples once merged
    # remove all INFO fields
    drop_info = subprocess.Popen(["bcftools", "annotate", "-x", "INFO", "-Ou", vcf], stdout=subprocess.PIPE)
    # remove every FORMAT field except KEEP_FORMAT (a KEEP_FORMAT field the VCF does not have is simply absent)
    keep_format = subprocess.Popen(["bcftools", "annotate", "-x", "^" + keep, "-Oz", "-o", str(out), "-"],
                                   stdin=drop_info.stdout)
    drop_info.stdout.close()
    if keep_format.wait() != 0 or drop_info.wait() != 0:
        sys.exit(f"bcftools annotate failed on {vcf}")
    # index the trimmed VCF (bcftools merge needs every input indexed)
    run(["bcftools", "index", "-f", "-t", out])
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge per-family normalised small-variant VCFs into one cohort VCF.")
    parser.add_argument("--table", required=True, type=Path,
                        help="families.tsv with an snv_vcf column (extra columns ignored)")
    parser.add_argument("--out", required=True, help="Output cohort VCF path (must end in .vcf.gz)")
    parser.add_argument("--threads", type=int, default=4,
                        help="Inputs trimmed at once, and bcftools merge / index threads (default 4)")
    args = parser.parse_args()

    # inputs: the table's snv_vcf column, one normalize_small_variants.py output per family. A family with a blank
    # snv_vcf (e.g. an SV-only family in a table shared with merge_sv_cohort.py) is skipped and noted in the QC
    if not args.table.is_file():
        sys.exit(f"input not found: {args.table}")
    inputs: list[str] = []
    skipped_families: list[str] = []
    with args.table.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "snv_vcf" not in (reader.fieldnames or []):
            sys.exit(f"{args.table}: missing column 'snv_vcf'")
        for row in reader:
            vcf = (row["snv_vcf"] or "").strip()
            if vcf:
                inputs.append(vcf)
            else:
                skipped_families.append((row.get("family_id") or "").strip() or "<unnamed>")

    out = Path(args.out)
    if not args.out.endswith(".vcf.gz"):
        sys.exit("--out must end in .vcf.gz")
    if out.exists():
        sys.exit(f"output exists, not overwriting: {out}")
    if len(inputs) < 2:
        sys.exit("need at least two input VCFs")
    for vcf in inputs:
        if not Path(vcf).is_file():
            sys.exit(f"input not found: {vcf}")
    if shutil.which("bcftools") is None:
        sys.exit("bcftools not on PATH")

    # a sample in two inputs would make bcftools merge fail (or rename it with --force-samples)
    samples_per_input = {vcf: run(["bcftools", "query", "-l", vcf]).split() for vcf in inputs}
    seen = {}
    for vcf, samples in samples_per_input.items():
        for s in samples:
            if s in seen:
                sys.exit(f"sample {s} is in both {seen[s]} and {vcf}")
            seen[s] = vcf
    qc = [f"inputs: {len(inputs)}, samples: {len(seen)}",
          f"FORMAT kept: {','.join(KEEP_FORMAT)} (if present); INFO dropped"]
    if skipped_families:
        qc.append(f"skipped families without snv_vcf ({len(skipped_families)}): {', '.join(skipped_families)}")

    # intermediate files go to a temporary directory next to the output, removed at the end
    out.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=out.name + ".work.", dir=out.parent))
    try:
        # trim fields, several inputs at a time (each input is an independent bcftools job); the record count of each
        # trimmed input goes to the QC, so an input much smaller than the others stands out
        with ThreadPoolExecutor(max_workers=args.threads) as pool:
            trimmed = list(pool.map(lambda iv: trim(iv[1], work / f"in{iv[0]}.vcf.gz"), enumerate(inputs, 1)))
        for vcf, t in zip(inputs, trimmed):
            qc.append(f"  {count_records(t):>10}  {vcf}")

        merged = work / "merged.vcf.gz"
        # merge the families; -m none: different ALTs at the same site stay separate records (the inputs are already
        # split to one ALT per record, which is what Talos reads);
        # -0: a family with no record at a site gets 0/0 there (a ./. in the family's own VCF stays ./.)
        merge = subprocess.Popen(["bcftools", "merge", "-m", "none", "-0", "--threads", str(args.threads), "-Ou"]
                                 + [str(t) for t in trimmed], stdout=subprocess.PIPE)
        # add cohort AC, AN and AF (each family's own values were removed with the other INFO fields)
        tags = subprocess.Popen(["bcftools", "+fill-tags", "-Oz", "-o", str(merged), "-", "--", "-t", "AC,AN,AF"],
                                stdin=merge.stdout)
        merge.stdout.close()
        if tags.wait() != 0 or merge.wait() != 0:
            sys.exit("bcftools merge | +fill-tags failed")
        # index the merged VCF
        run(["bcftools", "index", "-t", "--threads", args.threads, merged])

        # checks on the output: every sample present, records written, and no multi-allelic records left (one would
        # mean an input was not split by normalize_small_variants.py)
        n_samples = len(run(["bcftools", "query", "-l", merged]).split())
        if n_samples != len(seen):
            sys.exit(f"merged VCF has {n_samples} samples, inputs have {len(seen)}")
        n_records = count_records(merged)
        if n_records == 0:
            sys.exit("merged VCF has no records")
        multi = run(["bcftools", "view", "-H", "-i", "N_ALT>1", merged]).splitlines()
        if multi:
            sys.exit(f"{len(multi)} multi-allelic records after merging (inputs not split?), e.g. {multi[0][:100]}")
        qc.append(f"merged records: {n_records}, samples: {n_samples}")

        # all checks passed: move to the final name
        shutil.move(str(merged) + ".tbi", str(out) + ".tbi")
        shutil.move(str(merged), str(out))
    finally:
        shutil.rmtree(work, ignore_errors=True)

    Path(args.out[: -len(".vcf.gz")] + ".qc.txt").write_text("\n".join(qc) + "\n")
    print("\n".join(qc))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
