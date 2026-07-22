"""Command-line interface for heterojunction-mvp."""

from __future__ import annotations

import argparse
import json
import sys

from .core import HeterojunctionError, build_from_candidate_file, write_candidate_search


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="heterojunction-mvp")
    sub = parser.add_subparsers(dest="command", required=True)
    search = sub.add_parser("search", help="enumerate and rank matching supercells")
    search.add_argument("film")
    search.add_argument("substrate")
    search.add_argument("output")
    search.add_argument("--max-area-multiple", type=int, default=8)
    search.add_argument("--max-length-strain", type=float, default=0.03)
    search.add_argument("--max-angle-difference", type=float, default=1.0)
    search.add_argument("--max-total-atoms", type=int, default=20_000)
    search.add_argument("--max-pair-evaluations", type=int, default=250_000)
    search.add_argument("--max-cross-layer-pairs", type=int, default=4_000_000)
    search.add_argument("--limit", type=int, default=50)
    search.add_argument("--force", action="store_true")

    build = sub.add_parser("build", help="build one explicitly selected candidate")
    build.add_argument("film")
    build.add_argument("substrate")
    build.add_argument("candidate_file")
    build.add_argument("candidate_index", type=int)
    build.add_argument("output")
    build.add_argument(
        "--strain-allocation",
        choices=("substrate", "film", "split"),
        required=True,
    )
    build.add_argument("--gap", type=float, required=True)
    build.add_argument("--vacuum", type=float, required=True)
    build.add_argument("--minimum-distance", type=float, default=1.0)
    build.add_argument("--max-total-atoms", type=int, default=20_000)
    build.add_argument("--max-cross-layer-pairs", type=int, default=4_000_000)
    build.add_argument("--force", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.command == "search":
            result = write_candidate_search(
                args.film,
                args.substrate,
                args.output,
                max_area_multiple=args.max_area_multiple,
                max_length_strain=args.max_length_strain,
                max_angle_difference=args.max_angle_difference,
                max_total_atoms=args.max_total_atoms,
                max_pair_evaluations=args.max_pair_evaluations,
                max_cross_layer_pairs=args.max_cross_layer_pairs,
                limit=args.limit,
                force=args.force,
            )
        else:
            result = build_from_candidate_file(
                args.film,
                args.substrate,
                args.candidate_file,
                args.candidate_index,
                args.output,
                strain_allocation=args.strain_allocation,
                gap=args.gap,
                vacuum=args.vacuum,
                minimum_distance=args.minimum_distance,
                max_total_atoms=args.max_total_atoms,
                max_cross_layer_pairs=args.max_cross_layer_pairs,
                force=args.force,
            )
    except (HeterojunctionError, OSError) as exc:
        print(f"heterojunction-mvp: error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
