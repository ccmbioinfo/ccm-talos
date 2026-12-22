#!/usr/bin/env python3
# Normalise one small-variant VCF for the cohort merge. See README.md.
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

REFERENCE = "/hpf/largeprojects/tgnode/sandbox/rkhan/talos/resources/reference/ref.fa"
CANONICAL = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
REQUIRED_FORMAT = ("GT", "AD", "DP", "GQ")


def run(cmd: list[str]) -> str:
    return subprocess.run([str(c) for c in cmd], check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout


def pipe(cmds: list[list[str]], python_step=None):
    """cmds[0] | cmds[1] | ...; fails if any command fails. With python_step, the (text) VCF between the last two
    commands goes through python_step(lines_in, out) instead, and its return value is returned."""
    head = cmds[:-1] if python_step else cmds
    procs, prev = [], None
    for cmd in head:
        last = cmd is head[-1] and python_step is None
        p = subprocess.Popen([str(c) for c in cmd], stdin=prev, stdout=None if last else subprocess.PIPE)
        if prev is not None:
            prev.close()
        procs.append(p)
        prev = p.stdout
    result = None
    if python_step:
        tail = subprocess.Popen([str(c) for c in cmds[-1]], stdin=subprocess.PIPE)
        procs.append(tail)
        result = python_step(prev, tail.stdin)
        prev.close()
        tail.stdin.close()
    failed = [" ".join(p.args) for p in procs if p.wait() != 0]
    if failed:
        raise RuntimeError("command failed: " + " | ".join(failed))
    return result


def clear_bad_ad(lines_in, out) -> int:
    """Copy VCF lines (bytes), setting a sample's FORMAT/AD to missing (.) where it does not have one value per
    allele; returns the number of records changed. Other lines are written unchanged."""
    changed = 0
    for line in lines_in:
        if line.startswith(b"#"):
            out.write(line)
            continue
        fields = line.rstrip(b"\n").split(b"\t")
        keys = fields[8].split(b":") if len(fields) > 9 else []
        if b"AD" in keys:
            ad = keys.index(b"AD")
            n_alleles = fields[4].count(b",") + 2
            bad = False
            for s in range(9, len(fields)):
                values = fields[s].split(b":")
                if ad < len(values) and values[ad] != b"." and values[ad].count(b",") + 1 != n_alleles:
                    values[ad] = b"."
                    fields[s] = b":".join(values)
                    bad = True
            if bad:
                changed += 1
                line = b"\t".join(fields) + b"\n"
        out.write(line)
    return changed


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


def is_partial(gt: str) -> bool:
    alleles = re.split(r"[/|]", gt)
    return "." in alleles and any(a != "." for a in alleles)


def count_genotypes(vcf) -> dict[str, int]:
    """Counts of each GT string over all samples and records (streamed)."""
    counts: dict[str, int] = {}
    query = subprocess.Popen(["bcftools", "query", "-f", "[%GT\n]", str(vcf)], stdout=subprocess.PIPE,
                             universal_newlines=True)
    for line in query.stdout:
        gt = line.rstrip("\n")
        counts[gt] = counts.get(gt, 0) + 1
    if query.wait() != 0:
        sys.exit(f"bcftools query failed on {vcf}")
    return counts


def check_input(vcf: str) -> bool:
    """Fails on missing FORMAT fields or gVCF / symbolic ALTs. Returns whether FORMAT/LOD is present."""
    header = run(["bcftools", "view", "-h", vcf])
    for field in REQUIRED_FORMAT:
        if not re.search(rf"^##FORMAT=<ID={field},", header, flags=re.M):
            sys.exit(f"FORMAT/{field} not defined in {vcf}")
    # stream the ALT column and stop at the first bad allele
    query = subprocess.Popen(["bcftools", "query", "-f", "%CHROM:%POS\t%ALT\n", vcf],
                             stdout=subprocess.PIPE, universal_newlines=True)
    for line in query.stdout:
        where, alts = line.rstrip("\n").split("\t")
        for alt in alts.split(","):
            if alt == "." or alt.startswith("<") or "[" in alt or "]" in alt:
                query.kill()
                sys.exit(f"gVCF / symbolic ALT in small-variant VCF at {where}: {alt}")
    if query.wait() != 0:
        sys.exit(f"bcftools query failed on {vcf}")
    return bool(re.search(r"^##FORMAT=<ID=LOD,", header, flags=re.M))


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalise one small-variant VCF for the cohort merge.")
    parser.add_argument("--out", required=True, help="Output normalised VCF path (must end in .vcf.gz)")
    parser.add_argument("--ref", default=REFERENCE,
                        help="GRCh38 reference FASTA used by Talos, with its .fai (default: %(default)s)")
    parser.add_argument("--samples", default="",
                        help="Comma-separated samples to keep, in this order (default: all)")
    parser.add_argument("input", help="Small-variant VCF to normalise (may be joint-called)")
    args = parser.parse_args()

    out = Path(args.out)
    if not args.out.endswith(".vcf.gz"):
        sys.exit("--out must end in .vcf.gz")
    if out.exists():
        sys.exit(f"output exists, not overwriting: {out}")
    if not Path(args.input).is_file():
        sys.exit(f"input not found: {args.input}")
    if not (Path(args.ref).is_file() and Path(args.ref + ".fai").is_file()):
        sys.exit(f"reference or its .fai missing: {args.ref}")
    if shutil.which("bcftools") is None:
        sys.exit("bcftools not on PATH")

    # input checks (required FORMAT fields, no gVCF / symbolic ALTs) and the input record count for the QC
    has_lod = check_input(args.input)
    has_monoallelic = bool(re.search(r"^##FILTER=<ID=MONOALLELIC,", run(["bcftools", "view", "-h", args.input]),
                                     flags=re.M))
    records_in = count_records(Path(args.input))

    # write to a hidden temporary name, rename at the end
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.parent / f".{out.name}.partial.vcf.gz"
    try:
        # keep the requested samples (in that order) and canonical contigs only (chr1-22, X, Y)
        view = ["bcftools", "view"] + (["-s", args.samples] if args.samples else []) + \
               ["-t", ",".join(CANONICAL), "-Ou", args.input]
        steps = [view]
        # remove FORMAT/LOD: DRAGEN versions define it differently, which makes the cohort merge fail; unused downstream
        if has_lod:
            steps.append(["bcftools", "annotate", "-x", "FORMAT/LOD", "-Ou", "-"])
        # remove GLnexus's MONOALLELIC filter (an allele at an overlapping site that could not be joined into one
        # multi-allelic record, not a quality failure); Talos drops every non-PASS small variant. Records with no
        # other filter end up with FILTER "." (as all other GLnexus records already have), which Talos treats as PASS
        if has_monoallelic:
            steps.append(["bcftools", "annotate", "-x", "FILTER/MONOALLELIC", "-Ou", "-"])
        # left-align indels and split multi-allelic sites (one ALT per record); stop on a REF that disagrees with
        # the reference; overlapping alleles written as missing (.) instead of *
        steps.append(["bcftools", "norm", "-f", args.ref, "--check-ref", "e", "-m", "-any",
                      "--multi-overlaps", ".", "-Ou", "-"])
        # half-missing genotypes (./1, ./0; GLnexus writes them, and the split above makes more from e.g. ./2):
        # Hail cannot hold partial calls and makes them fully missing, which would lose those carriers. Set the
        # missing allele to reference: ./1 -> 0/1, ./0 -> 0/0 (same rule as normalize_sv.py)
        steps.append(["bcftools", "+setGT", "-Ov", "-", "--", "-t", "./x", "-n", "0"])
        # remove duplicate records (same CHROM, POS, REF and ALT)
        steps.append(["bcftools", "norm", "--rm-dup", "exact", "-Oz", "-o", tmp, "-"])
        # between those two, in Python (clear_bad_ad): an AD without one value per allele is set to missing. Sources
        # that split multi-allelic sites without splitting AD (the crg2 exome pipeline, e.g. C>T with AD 2,1,0) leave
        # the whole site's values on each allele; which one belongs to the record cannot be told, and bcftools merge
        # refuses them. GT, DP and GQ are kept
        ad_set_missing = pipe(steps, clear_bad_ad)
        # index the output
        run(["bcftools", "index", "-f", "-t", tmp])

        # checks on the output
        samples = ",".join(run(["bcftools", "query", "-l", tmp]).split())
        if args.samples and samples != args.samples:
            sys.exit(f"output samples {samples} != --samples {args.samples}")
        records_out = count_records(tmp)
        if records_out == 0:
            sys.exit("no records after normalisation")
        contigs = {line.split("\t")[0] for line in run(["bcftools", "index", "-s", tmp]).splitlines()}
        if contigs - set(CANONICAL):
            sys.exit(f"non-canonical contigs remain: {sorted(contigs - set(CANONICAL))}")
        if re.search(r"^##FORMAT=<ID=LOD,", run(["bcftools", "view", "-h", tmp]), flags=re.M):
            sys.exit("FORMAT/LOD still present")
        # no half-missing genotypes left
        gts = count_genotypes(tmp)
        partial = sum(n for gt, n in gts.items() if is_partial(gt))
        if partial:
            sys.exit(f"{partial} half-missing genotypes remain after +setGT")

        # all checks passed: move to the final name
        shutil.move(str(tmp) + ".tbi", str(out) + ".tbi")
        shutil.move(str(tmp), str(out))
    finally:
        for leftover in (tmp, Path(str(tmp) + ".tbi")):
            if leftover.exists():
                leftover.unlink()

    qc = {"input": args.input, "reference": args.ref, "records_in": records_in, "records_out": records_out,
          "samples": samples, "lod_removed": int(has_lod), "monoallelic_filter_removed": int(has_monoallelic),
          "records_ad_wrong_count_set_missing": ad_set_missing}
    Path(args.out[: -len(".vcf.gz")] + ".qc.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in qc.items()))
    print(f"{records_in} records in -> {records_out} written to {out} (samples {samples})")


if __name__ == "__main__":
    main()
