"""Command-line interface for the neuro-target-discovery toolkit.

Subcommands
-----------
``bbb``
    Score blood-brain-barrier desirability for explicit descriptors or for the
    bundled synthetic compound set.
``aggregate``
    Score aggregation propensity for a sequence or the bundled peptide set.
``prioritise``
    Rank CNS targets from the bundled synthetic evidence table.
``demo``
    Run all three modules and print a combined report.
"""

from __future__ import annotations

import argparse
import json
import sys
from typing import Sequence

from . import __version__
from .aggregation import AggregationWeights, score_aggregation
from .bbb import PhysChemDescriptors, cns_mpo_score
from .datasets import dataset_disclaimer, load_compounds, load_peptides
from .prioritisation import PriorityWeights, load_target_evidence, prioritise_targets
from .report import (
    DISCLAIMER_LINE,
    banner,
    render_aggregation_report,
    render_bbb_report,
    render_prioritisation_report,
)

__all__ = ["build_parser", "main"]


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser for the ``neuro-target`` console script."""
    parser = argparse.ArgumentParser(
        prog="neuro-target",
        description=(
            "Transparent CNS drug-discovery reasoning: BBB desirability, peptide "
            "aggregation propensity and explainable target prioritisation. "
            "All bundled data is synthetic."
        ),
    )
    parser.add_argument("--version", action="version", version=f"neuro-target {__version__}")
    parser.add_argument("--json", action="store_true", help="emit machine-readable JSON")
    sub = parser.add_subparsers(dest="command", required=True)

    bbb = sub.add_parser("bbb", help="CNS MPO desirability scoring")
    bbb.add_argument("--name", default="query compound")
    bbb.add_argument("--mw", type=float, help="molecular weight (Da)")
    bbb.add_argument("--clogp", type=float, help="calculated logP")
    bbb.add_argument("--clogd", type=float, default=None, help="calculated logD at pH 7.4")
    bbb.add_argument("--tpsa", type=float, help="topological polar surface area (A^2)")
    bbb.add_argument("--hbd", type=int, help="hydrogen bond donor count")
    bbb.add_argument("--pka", type=float, default=None, help="pKa of the most basic centre")
    bbb.add_argument(
        "--dataset",
        action="store_true",
        help="score the bundled synthetic compound set instead of explicit descriptors",
    )

    agg = sub.add_parser("aggregate", help="peptide aggregation propensity scoring")
    agg.add_argument("--sequence", help="one-letter amino-acid sequence")
    agg.add_argument("--name", default="peptide")
    agg.add_argument("--window", type=int, default=7, help="sliding window length")
    agg.add_argument("--threshold", type=float, default=0.55, help="hot-spot threshold")
    agg.add_argument("--ph", type=float, default=7.4)
    agg.add_argument(
        "--dataset",
        action="store_true",
        help="score the bundled synthetic peptide set instead of --sequence",
    )

    pri = sub.add_parser("prioritise", help="rank CNS targets from the evidence table")
    pri.add_argument("--evidence", default=None, help="path to a custom evidence JSON file")
    pri.add_argument("--top", type=int, default=10, help="number of targets to report")
    pri.add_argument("--w-specificity", type=float, default=0.30)
    pri.add_argument("--w-tractability", type=float, default=0.25)
    pri.add_argument("--w-causal", type=float, default=0.30)
    pri.add_argument("--w-safety", type=float, default=0.15)

    sub.add_parser("demo", help="run all three modules on the bundled synthetic data")
    return parser


def _run_bbb(args: argparse.Namespace) -> tuple[str, object]:
    if args.dataset:
        compounds = load_compounds()
    else:
        missing = [
            flag
            for flag, value in (
                ("--mw", args.mw),
                ("--clogp", args.clogp),
                ("--tpsa", args.tpsa),
                ("--hbd", args.hbd),
            )
            if value is None
        ]
        if missing:
            raise SystemExit(
                "missing required descriptors: " + ", ".join(missing)
                + " (or pass --dataset to score the bundled synthetic compounds)"
            )
        compounds = [
            PhysChemDescriptors(
                name=args.name,
                mw=args.mw,
                clogp=args.clogp,
                clogd=args.clogd,
                tpsa=args.tpsa,
                hbd=args.hbd,
                pka=args.pka,
            )
        ]
    results = [cns_mpo_score(c) for c in compounds]
    return render_bbb_report(results), [r.as_dict() for r in results]


def _run_aggregate(args: argparse.Namespace) -> tuple[str, object]:
    weights = AggregationWeights()
    if args.dataset:
        peptides = load_peptides()
    else:
        if not args.sequence:
            raise SystemExit("provide --sequence or --dataset")
        peptides = [{"name": args.name, "sequence": args.sequence, "design": "user supplied"}]
    profiles = [
        score_aggregation(
            sequence=p["sequence"],
            name=p["name"],
            window_size=args.window,
            threshold=args.threshold,
            ph=args.ph,
            weights=weights,
        )
        for p in peptides
    ]
    return render_aggregation_report(profiles), [p.as_dict() for p in profiles]


def _run_prioritise(args: argparse.Namespace) -> tuple[str, object]:
    weights = PriorityWeights(
        specificity=args.w_specificity,
        tractability=args.w_tractability,
        causal=args.w_causal,
        safety=args.w_safety,
    )
    records = load_target_evidence(args.evidence)
    ranked = prioritise_targets(records, weights=weights, top_n=args.top)
    return render_prioritisation_report(ranked), [t.as_dict() for t in ranked]


def _run_demo() -> tuple[str, object]:
    compounds = load_compounds()[:4]
    bbb_results = [cns_mpo_score(c) for c in compounds]
    peptides = load_peptides()[:4]
    profiles = [score_aggregation(p["sequence"], name=p["name"]) for p in peptides]
    ranked = prioritise_targets(load_target_evidence(), top_n=8)

    text = "\n\n".join(
        [
            banner("neuro-target-discovery demo (synthetic data)"),
            dataset_disclaimer(),
            render_bbb_report(bbb_results),
            render_aggregation_report(profiles),
            render_prioritisation_report(ranked),
        ]
    )
    payload = {
        "bbb": [r.as_dict() for r in bbb_results],
        "aggregation": [p.as_dict() for p in profiles],
        "prioritisation": [t.as_dict() for t in ranked],
        "disclaimer": DISCLAIMER_LINE,
    }
    return text, payload


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point for the ``neuro-target`` console script."""
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "bbb":
        text, payload = _run_bbb(args)
    elif args.command == "aggregate":
        text, payload = _run_aggregate(args)
    elif args.command == "prioritise":
        text, payload = _run_prioritise(args)
    elif args.command == "demo":
        text, payload = _run_demo()
    else:  # pragma: no cover - argparse enforces the choices
        parser.error(f"unknown command {args.command!r}")
        return 2

    if args.json:
        json.dump(payload, sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        print(text)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
