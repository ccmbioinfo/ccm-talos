#!/usr/bin/env python3
"""Merge two or more Talos full-results JSON files (with disjoint samples) into one history JSON."""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Any


def load_result(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text())
    if not isinstance(data, dict) or not isinstance(data.get("results"), dict) or not isinstance(data.get("metadata"), dict):
        sys.exit(f"{path}: not a valid Talos results JSON")
    return data


def merge_results(paths: list[Path]) -> dict[str, Any]:
    merged_results: dict[str, Any] = {}
    merged_panels: dict[str, Any] = {}
    family_breakdown: dict[str, int] = {}
    no_variants: set[str] = set()
    version = ""
    latest_evidence_date = ""
    latest_run_datetime = ""

    for path in paths:
        data = load_result(path)
        ver = str(data.get("version", ""))
        if not version:
            version = ver
        elif ver and ver != version:
            print(f"WARNING: {path} has version {ver!r} (expected {version!r})", file=sys.stderr)

        for sample_id, entry in data["results"].items():
            if sample_id in merged_results:
                sys.exit(f"Duplicate sample_id {sample_id!r} found in {path}")
            merged_results[sample_id] = entry

        meta = data["metadata"]
        merged_panels.update(meta.get("panels") or {})
        no_variants.update(meta.get("samples_with_no_variants") or [])
        for fam_size, count in (meta.get("family_breakdown") or {}).items():
            family_breakdown[fam_size] = family_breakdown.get(fam_size, 0) + int(count)
        if (ed := str(meta.get("evidence_date") or "")) > latest_evidence_date:
            latest_evidence_date = ed
        if (rd := str(meta.get("run_datetime") or "")) > latest_run_datetime:
            latest_run_datetime = rd

    return {
        "results": merged_results,
        "metadata": {
            "version": version,
            "family_breakdown": family_breakdown,
            "input_file": "",
            "panels": merged_panels,
            "evidence_date": latest_evidence_date,
            "run_datetime": latest_run_datetime,
            "variant_breakdown": {},
            "samples_with_no_variants": sorted(no_variants),
            "unused_ext_labels": [],
        },
        "version": version,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", required=True, type=Path, help="Combined history JSON output path")
    parser.add_argument("inputs", nargs="+", type=Path, help="One or more Talos *_full_results_*.json files")
    args = parser.parse_args()

    merged = merge_results(args.inputs)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.output.with_name(f"{args.output.name}.{os.getpid()}.partial")
    tmp.write_text(json.dumps(merged, indent=2) + "\n")
    os.replace(tmp, args.output)
    print(f"Merged {len(args.inputs)} files ({len(merged['results'])} samples) -> {args.output}")


if __name__ == "__main__":
    main()
