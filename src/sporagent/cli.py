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
    if args.command in {"search", "batch"}:
        records, evidence = load_catalog(args.snapshot)
        matched = search(records, "" if args.deepseek else args.query, args.modality, args.extent, args.with_he)
        if args.command == "batch" and args.accession:
            matched = [row for row in matched if row["accession"] in args.accession]
        if args.deepseek:
            matched, model = rank_with_deepseek(matched, args.query)
            evidence["ranking_model"] = model
        if args.command == "search":
            write_result({"source":evidence,"count":len(matched),"datasets":matched}, args.output)
            return
        try:
            from .batch import run_batch
        except ImportError as exc:
            raise ValueError("Batch processing requires the sporagent[matrix] dependencies") from exc
        result = run_batch(matched,evidence,args.out,mpp=args.mpp,cofactor=args.cofactor,tissues=args.tissue,
                           technology=args.modality,paired_only=args.paired_only,limit=args.limit,plan_only=args.plan_only,
                           max_download_mib=args.max_download_mib,mask_set=args.mask_set)
        labels = [sample.get("labels",[]) for sample in result["slices"]]
        write_result({"report":str(args.out / ("plan.json" if args.plan_only else "index.html")),"cohorts":len(matched),"slices":len(labels),
                      "registered_he":sum("2" in tags for tags in labels),"cell_maps":sum("3" in tags for tags in labels),
                      "downloaded_bytes":result["downloaded_bytes"],"project_errors":result["project_errors"],
                      "unselected_tissue_ids":result.get("unselected_tissue_ids",[])})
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


def search_arguments(find):
    find.add_argument("query", nargs="?", default="", help="Search cohort names, publications or technologies")
    find.add_argument("--modality", help="Limit results to a catalog technology, for example IMC")
    find.add_argument("--extent", choices=("ROI", "WSI"))
    find.add_argument("--with-he", action="store_true", help="Return cohorts with published H&E availability")
    find.add_argument("--deepseek", action="store_true", help="Rank verified records using installed SRAgent-spatial")
    find.add_argument("--snapshot", type=Path, help="A saved copy of the official SPORA browser HTML")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    find = commands.add_parser("search", help="Find cohorts in the official SPORA catalog")
    search_arguments(find)
    find.add_argument("--output", type=Path, help="Write evidence and results to a new JSON file")
    batch = commands.add_parser("batch", help="Search, download and verify SPORA slices, then build matrices")
    search_arguments(batch)
    batch.add_argument("--out", required=True, type=Path, help="Directory for downloads, matrices and evidence")
    batch.add_argument("--accession", action="append", help="Process only this official cohort accession, repeatable")
    batch.add_argument("--tissue", action="append", default=[], help="Process only this exact tissue ID, repeatable")
    batch.add_argument("--paired-only", action="store_true", help="Only plan tissues marked exactly aligned with H&E")
    batch.add_argument("--limit", type=int, help="Maximum unique slices to plan or process")
    batch.add_argument("--max-download-mib", type=float, help="Cap new bytes for this invocation; verified cache can be reused")
    batch.add_argument("--plan-only", action="store_true", help="Read cohort metadata and list slices without fetching images")
    batch.add_argument("--mpp", type=float, default=1.0, help="Select a released pixel resolution")
    batch.add_argument("--cofactor", type=float, default=5.0, help="Explicit arcsinh cofactor (default 5)")
    batch.add_argument("--mask-set", help="Select an instance mask set, for example instances_virtues")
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
