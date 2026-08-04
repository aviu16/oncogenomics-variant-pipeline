"""CSV, JSON, Markdown, and SVG output helpers."""

from __future__ import annotations

import csv
import html
import json
from pathlib import Path
from typing import Any


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")


def _svg_bar_chart(title: str, values: dict[str, int], width: int = 900) -> str:
    items = list(values.items())
    height = 100 + 46 * max(1, len(items))
    max_value = max(values.values(), default=1)
    chart_left = 170
    chart_width = width - chart_left - 90
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="30" y="38" font-family="Arial" font-size="24" font-weight="700" fill="#17324d">{title}</text>',
    ]
    for index, (label, value) in enumerate(items):
        y = 70 + index * 46
        bar_width = 0 if max_value == 0 else int(chart_width * value / max_value)
        parts.extend(
            [
                f'<text x="30" y="{y + 22}" font-family="Arial" font-size="16" fill="#222">{label}</text>',
                f'<rect x="{chart_left}" y="{y}" width="{bar_width}" height="28" rx="4" fill="#245b78"/>',
                f'<text x="{chart_left + bar_width + 10}" y="{y + 21}" font-family="Arial" font-size="15" fill="#222">{value}</text>',
            ]
        )
    parts.append("</svg>")
    return "\n".join(parts)


def write_svg(path: Path, title: str, values: dict[str, int]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(_svg_bar_chart(title, values), encoding="utf-8")


def write_report(
    path: Path,
    study_id: str,
    genes: list[str],
    summary: dict[str, Any],
) -> None:
    recurrent = summary["recurrent_protein_changes"][:10]
    top_changes = "\n".join(
        f"- {item['gene']} {item['protein_change']}: {item['count']} records" for item in recurrent
    ) or "- No recurrent protein changes were returned."
    associations = "\n".join(
        "| {gene_a} | {gene_b} | {both} | {odds_ratio:.2f} | {p_value:.3g} | {q_value:.3g} | {direction} |".format(
            **item
        )
        for item in summary["pairwise_gene_associations"][:10]
    )
    gene_table = "\n".join(
        f"| {gene} | {count} |" for gene, count in summary["gene_counts"].items()
    )
    consequence_table = "\n".join(
        f"| {name} | {count} |" for name, count in summary["consequence_counts"].items()
    )
    text = f"""# OncoVariant analysis report

## Scope

- Study: `{study_id}`
- Selected genes: {", ".join(genes)}
- Study samples: {summary['total_study_samples']}
- Normalized variant records: {summary['total_variants']}
- Samples with at least one selected-panel mutation: {summary['mutated_samples_in_panel']}
- High-impact consequences in selected genes: {summary['high_impact_variants']}

## Methods

The pipeline queried the public cBioPortal API separately for each Entrez gene,
cached the raw JSON responses, normalized nested mutation records, calculated
tumour variant allele fraction as `alt / (alt + ref)` when read counts were
available, and summarized selected-panel mutation burden, consequence classes,
recurrent protein changes, and gene-level VAF distributions. Gene-level median
VAF confidence intervals use 2,000 deterministic bootstrap resamples. Pairwise
gene associations use two-sided Fisher exact tests across all study samples with
Benjamini-Hochberg false-discovery-rate correction.

## Mutation counts by gene

| Gene | Variant records |
|---|---:|
{gene_table}

## Consequence distribution

| Consequence | Records |
|---|---:|
{consequence_table}

## Recurrent protein changes

{top_changes}

## Pairwise gene associations

| Gene A | Gene B | Both | Odds ratio | P value | FDR q value | Direction |
|---|---|---:|---:|---:|---:|---|
{associations}

## Interpretation limits

This is a selected-gene analysis, not whole-exome mutation burden. Counts may
include multiple variants per sample and should not be interpreted as clinical
prevalence. The project is for reproducible research-software demonstration and
does not provide medical advice.
"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_dashboard(
    path: Path,
    study_id: str,
    genes: list[str],
    summary: dict[str, Any],
) -> None:
    gene_rows = "".join(
        f"<tr><td>{html.escape(gene)}</td><td>{count}</td></tr>"
        for gene, count in summary["gene_counts"].items()
    )
    association_rows = "".join(
        "<tr><td>{gene_a}</td><td>{gene_b}</td><td>{both}</td>"
        "<td>{odds_ratio:.2f}</td><td>{q_value:.3g}</td><td>{direction}</td></tr>".format(
            **item
        )
        for item in summary["pairwise_gene_associations"][:10]
    )
    recurrent_rows = "".join(
        f"<tr><td>{html.escape(item['gene'])}</td>"
        f"<td>{html.escape(item['protein_change'])}</td><td>{item['count']}</td></tr>"
        for item in summary["recurrent_protein_changes"][:10]
    )
    sample_rate = 100 * summary["panel_mutated_sample_rate"]
    document = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>OncoVariant results</title>
  <style>
    :root {{ --ink:#102a43; --blue:#245b78; --pale:#eef6fa; --line:#d8e2e8; }}
    * {{ box-sizing:border-box; }}
    body {{ margin:0; font-family:Inter,Arial,sans-serif; color:#1f2933; background:#f6f8fa; }}
    main {{ max-width:1120px; margin:auto; padding:48px 24px 72px; }}
    h1 {{ color:var(--ink); margin:0 0 8px; font-size:42px; }}
    .subtitle {{ color:#52606d; margin:0 0 30px; }}
    .cards {{ display:grid; grid-template-columns:repeat(4,1fr); gap:16px; }}
    .card, section {{ background:white; border:1px solid var(--line); border-radius:14px; box-shadow:0 8px 24px #102a430d; }}
    .card {{ padding:22px; }}
    .value {{ color:var(--blue); font-size:32px; font-weight:800; }}
    .label {{ color:#52606d; font-size:14px; margin-top:4px; }}
    section {{ margin-top:22px; padding:24px; }}
    .grid {{ display:grid; grid-template-columns:1fr 1fr; gap:22px; }}
    h2 {{ color:var(--ink); margin:0 0 16px; }}
    table {{ width:100%; border-collapse:collapse; }}
    th,td {{ padding:10px 12px; border-bottom:1px solid var(--line); text-align:left; }}
    th {{ color:var(--ink); background:var(--pale); }}
    img {{ width:100%; height:auto; }}
    .note {{ color:#52606d; font-size:14px; line-height:1.55; }}
    @media (max-width:800px) {{ .cards,.grid {{ grid-template-columns:1fr; }} }}
  </style>
</head>
<body><main>
  <h1>OncoVariant</h1>
  <p class="subtitle">Public TCGA somatic-variant analysis · {html.escape(study_id)} · {html.escape(', '.join(genes))}</p>
  <div class="cards">
    <div class="card"><div class="value">{summary['total_study_samples']:,}</div><div class="label">study samples</div></div>
    <div class="card"><div class="value">{summary['total_variants']:,}</div><div class="label">normalized variants</div></div>
    <div class="card"><div class="value">{sample_rate:.1f}%</div><div class="label">samples altered in selected panel</div></div>
    <div class="card"><div class="value">{summary['high_impact_variants']:,}</div><div class="label">high-impact consequences</div></div>
  </div>
  <section class="grid"><div><h2>Variants by gene</h2><img src="mutation_counts_by_gene.svg" alt="Mutation records by gene"></div>
  <div><h2>Consequence distribution</h2><img src="mutation_consequences.svg" alt="Mutation consequence distribution"></div></section>
  <section class="grid"><div><h2>Gene counts</h2><table><thead><tr><th>Gene</th><th>Records</th></tr></thead><tbody>{gene_rows}</tbody></table></div>
  <div><h2>Recurrent protein changes</h2><table><thead><tr><th>Gene</th><th>Change</th><th>Records</th></tr></thead><tbody>{recurrent_rows}</tbody></table></div></section>
  <section><h2>Pairwise gene associations</h2><table><thead><tr><th>Gene A</th><th>Gene B</th><th>Both</th><th>Odds ratio</th><th>FDR q</th><th>Direction</th></tr></thead><tbody>{association_rows}</tbody></table></section>
  <section><h2>Interpretation</h2><p class="note">This is a selected-gene research analysis, not whole-exome mutation burden. Counts may include multiple variants per sample and are not clinical prevalence estimates. Pairwise tests use two-sided Fisher exact tests with Benjamini-Hochberg correction. Results are for research-software demonstration, not medical decision-making.</p></section>
</main></body></html>"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(document, encoding="utf-8")
