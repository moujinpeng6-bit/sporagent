"""Command-line entry points for discovery and matrix generation."""

import argparse
import json
from pathlib import Path
import sys

from .catalog import load_catalog, rank_with_deepseek, search


def write_result(result, path=None):
    content = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if path is None:
        print(content, end="")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="utf-8") as stream:
            stream.write(content)


def matrix_arguments(parser):
    parser.add_argument("--dataset-dir", required=True, type=Path, help="Local root of an official SPORA cohort")
    parser.add_argument("--tissue", required=True, help="Exact tissue_id from metadata/tissues.parquet")
    parser.add_argument("--modality", required=True, help="The multiplex modality directory, for example imc")
    parser.add_argument("--mpp", type=float, default=1.0, help="Pixel size of the existing image and mask grids")
    parser.add_argument("--cofactor", type=float, help="Add a separate arcsinh-normalized layer with this cofactor")
    parser.add_argument("--mask-set", help="Choose an instance-mask directory such as instances_virtues")
    parser.add_argument("--output", required=True, type=Path, help="A new .h5ad file")


def run(args):
    if args.command == "search":
        records, evidence = load_catalog(args.snapshot)
        matched = search(records, "" if args.deepseek else args.query, args.modality, args.extent, args.with_he)
        if args.deepseek:
            matched, model = rank_with_deepseek(matched, args.query)
            evidence["ranking_model"] = model
        write_result({"source":evidence,"count":len(matched),"datasets":matched}, args.output)
        return

    catalog_record = None
    if args.command == "run":
        records, evidence = load_catalog(args.snapshot)
        candidates = [row for row in records if row["dataset"] == args.dataset_dir.resolve().name
                      and (args.accession is None or row["accession"] == args.accession)]
        if len(candidates) != 1:
            raise ValueError("The local directory must match one verified SPORA cohort name and accession")
        catalog_record = {**candidates[0], "catalog_evidence":evidence}

    try:
        from .matrix import build_matrix
    except ImportError as exc:
        raise ValueError("Matrix building requires the sporagent[matrix] dependencies") from exc
    result = build_matrix(args.dataset_dir.resolve(), args.tissue, args.modality.lower(), args.mpp,
                          args.output, cofactor=args.cofactor, catalog_record=catalog_record, mask_set=args.mask_set)
    write_result(result)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    find = commands.add_parser("search", help="Find cohorts in the official SPORA catalog")
    find.add_argument("query", nargs="?", default="", help="Search cohort names, publications or technologies")
    find.add_argument("--modality", help="Limit results to a catalog technology, for example IMC")
    find.add_argument("--extent", choices=("ROI", "WSI"))
    find.add_argument("--with-he", action="store_true", help="Return cohorts with published H&E availability")
    find.add_argument("--deepseek", action="store_true", help="Rank verified records using installed SRAgent-spatial")
    find.add_argument("--snapshot", type=Path, help="A saved copy of the official SPORA browser HTML")
    find.add_argument("--output", type=Path, help="Write evidence and results to a new JSON file")
    matrix_arguments(commands.add_parser("normalize", help="Build a matrix from a downloaded SPORA tissue"))
    pipeline = commands.add_parser("run", help="Find the corresponding official cohort and build its local matrix")
    matrix_arguments(pipeline)
    pipeline.add_argument("--accession", help="Exact catalog accession, for example BIA-SPORA-001")
    pipeline.add_argument("--snapshot", type=Path, help="A saved copy of the official SPORA browser HTML")
    args = parser.parse_args(argv)
    try:
        run(args)
    except (ValueError, RuntimeError, OSError, KeyError) as exc:
        print(f"sporagent: {exc}", file=sys.stderr)
        return 1
    return 0
