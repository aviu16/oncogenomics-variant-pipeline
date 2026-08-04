"""Command-line entry point for the OncoVariant pipeline."""

from __future__ import annotations

import argparse
from pathlib import Path

from .analysis import normalize_mutations, summarize
from .client import CBioPortalClient
from .reporting import write_csv, write_dashboard, write_json, write_report, write_svg


DEFAULT_STUDY = "brca_tcga_pan_can_atlas_2018"
DEFAULT_GENES = {
    "TP53": 7157,
    "PIK3CA": 5290,
    "BRCA1": 672,
    "BRCA2": 675,
    "ESR1": 2099,
    "ERBB2": 2064,
    "PTEN": 5728,
    "AKT1": 207,
}


def parse_genes(values: list[str] | None) -> dict[str, int]:
    if not values:
        return dict(DEFAULT_GENES)
    genes: dict[str, int] = {}
    for value in values:
        try:
            symbol, entrez = value.split(":", 1)
            genes[symbol.upper()] = int(entrez)
        except (ValueError, TypeError) as exc:
            raise argparse.ArgumentTypeError(
                f"Invalid gene '{value}'. Use SYMBOL:ENTREZ_ID, for example TP53:7157."
            ) from exc
    return genes


def run_pipeline(args: argparse.Namespace) -> int:
    output_dir = Path(args.output_dir)
    raw_dir = output_dir / "raw"
    genes = parse_genes(args.genes)
    client = CBioPortalClient(cache_dir=raw_dir)

    sample_ids = client.sample_ids(args.study_id, refresh=args.refresh)
    raw_mutations = client.panel_mutations(args.study_id, genes, refresh=args.refresh)
    normalized = normalize_mutations(raw_mutations)
    summary = summarize(normalized, total_study_samples=len(sample_ids))
    summary["study_id"] = args.study_id
    summary["genes"] = genes

    write_csv(output_dir / "mutations.csv", normalized)
    write_json(output_dir / "summary.json", summary)
    write_report(output_dir / "report.md", args.study_id, list(genes), summary)
    write_svg(
        output_dir / "mutation_counts_by_gene.svg",
        "Mutation records by gene",
        summary["gene_counts"],
    )
    write_svg(
        output_dir / "mutation_consequences.svg",
        "Mutation consequence distribution",
        dict(list(summary["consequence_counts"].items())[:12]),
    )
    write_dashboard(output_dir / "index.html", args.study_id, list(genes), summary)
    print(
        f"Analyzed {summary['total_variants']} variants across "
        f"{summary['mutated_samples_in_panel']} samples; outputs: {output_dir.resolve()}"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="oncovariant")
    subparsers = parser.add_subparsers(dest="command", required=True)
    run = subparsers.add_parser("run", help="Fetch, normalize, analyze, and report mutations")
    run.add_argument("--study-id", default=DEFAULT_STUDY)
    run.add_argument("--genes", nargs="*", help="Gene entries in SYMBOL:ENTREZ_ID form")
    run.add_argument("--output-dir", default="outputs")
    run.add_argument("--refresh", action="store_true", help="Bypass cached API responses")
    run.set_defaults(func=run_pipeline)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)
