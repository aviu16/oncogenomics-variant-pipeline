"""Normalization and deterministic summary statistics for mutation records."""

from __future__ import annotations

import math
import random
import statistics
from collections import Counter, defaultdict
from itertools import combinations
from typing import Any, Iterable


HIGH_IMPACT_TYPES = {
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Nonsense_Mutation",
    "Nonstop_Mutation",
    "Splice_Site",
    "Translation_Start_Site",
}


def _integer(value: Any) -> int | None:
    if value in (None, "", "."):
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def normalize_mutation(row: dict[str, Any]) -> dict[str, Any]:
    alt_count = _integer(row.get("tumorAltCount"))
    ref_count = _integer(row.get("tumorRefCount"))
    depth = None if alt_count is None or ref_count is None else alt_count + ref_count
    vaf = None if not depth else alt_count / depth
    gene = row.get("gene") or {}
    return {
        "study_id": row.get("studyId", ""),
        "sample_id": row.get("sampleId", ""),
        "patient_id": row.get("patientId", ""),
        "gene": gene.get("hugoGeneSymbol", ""),
        "entrez_gene_id": row.get("entrezGeneId") or gene.get("entrezGeneId"),
        "chromosome": row.get("chr", ""),
        "start_position": row.get("startPosition"),
        "reference_allele": row.get("referenceAllele", ""),
        "variant_allele": row.get("variantAllele", ""),
        "variant_type": row.get("variantType", ""),
        "mutation_type": row.get("mutationType", "Unknown"),
        "protein_change": row.get("proteinChange", ""),
        "tumor_alt_count": alt_count,
        "tumor_ref_count": ref_count,
        "tumor_depth": depth,
        "variant_allele_fraction": None if vaf is None else round(vaf, 6),
        "high_impact": row.get("mutationType") in HIGH_IMPACT_TYPES,
    }


def normalize_mutations(rows: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    normalized = [normalize_mutation(row) for row in rows]
    return sorted(
        normalized,
        key=lambda row: (
            row["gene"],
            row["sample_id"],
            row["chromosome"],
            row["start_position"] or 0,
        ),
    )


def bootstrap_median_ci(
    values: list[float],
    iterations: int = 2000,
    confidence: float = 0.95,
    seed: int = 162002,
) -> dict[str, float | int | None]:
    clean = [float(value) for value in values if value is not None and math.isfinite(value)]
    if not clean:
        return {"n": 0, "median": None, "lower": None, "upper": None}
    rng = random.Random(seed)
    medians = []
    for _ in range(iterations):
        medians.append(statistics.median(rng.choice(clean) for _ in clean))
    medians.sort()
    alpha = (1.0 - confidence) / 2.0
    lower_index = max(0, int(alpha * (iterations - 1)))
    upper_index = min(iterations - 1, int((1.0 - alpha) * (iterations - 1)))
    return {
        "n": len(clean),
        "median": round(statistics.median(clean), 6),
        "lower": round(medians[lower_index], 6),
        "upper": round(medians[upper_index], 6),
    }


def _hypergeometric_probability(a: int, row_total: int, col_total: int, n: int) -> float:
    return math.comb(col_total, a) * math.comb(n - col_total, row_total - a) / math.comb(n, row_total)


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Return a two-sided Fisher exact p-value for a 2x2 contingency table."""
    n = a + b + c + d
    row_total = a + b
    col_total = a + c
    lower = max(0, row_total - (n - col_total))
    upper = min(row_total, col_total)
    observed = _hypergeometric_probability(a, row_total, col_total, n)
    p_value = 0.0
    for value in range(lower, upper + 1):
        probability = _hypergeometric_probability(value, row_total, col_total, n)
        if probability <= observed + 1e-15:
            p_value += probability
    return min(1.0, p_value)


def pairwise_gene_associations(
    rows: list[dict[str, Any]], total_study_samples: int
) -> list[dict[str, Any]]:
    sample_genes: dict[str, set[str]] = defaultdict(set)
    genes = sorted({row["gene"] for row in rows if row["gene"]})
    for row in rows:
        sample_genes[row["sample_id"]].add(row["gene"])

    tests: list[dict[str, Any]] = []
    for gene_a, gene_b in combinations(genes, 2):
        both = sum(gene_a in observed and gene_b in observed for observed in sample_genes.values())
        only_a = sum(
            gene_a in observed and gene_b not in observed for observed in sample_genes.values()
        )
        only_b = sum(
            gene_b in observed and gene_a not in observed for observed in sample_genes.values()
        )
        neither = total_study_samples - both - only_a - only_b
        p_value = fisher_exact_two_sided(both, only_a, only_b, neither)
        odds_ratio = ((both + 0.5) * (neither + 0.5)) / (
            (only_a + 0.5) * (only_b + 0.5)
        )
        tests.append(
            {
                "gene_a": gene_a,
                "gene_b": gene_b,
                "both": both,
                "only_a": only_a,
                "only_b": only_b,
                "neither": neither,
                "odds_ratio": round(odds_ratio, 6),
                "p_value": p_value,
            }
        )

    ordered = sorted(tests, key=lambda item: item["p_value"])
    test_count = len(ordered)
    running_min = 1.0
    for reverse_index, item in enumerate(reversed(ordered), start=1):
        rank = test_count - reverse_index + 1
        adjusted = min(1.0, item["p_value"] * test_count / rank)
        running_min = min(running_min, adjusted)
        item["q_value"] = running_min
    for item in ordered:
        item["p_value"] = round(item["p_value"], 10)
        item["q_value"] = round(item["q_value"], 10)
        item["direction"] = "co-occurrence" if item["odds_ratio"] > 1 else "mutual-exclusion"
    return ordered


def summarize(rows: list[dict[str, Any]], total_study_samples: int) -> dict[str, Any]:
    gene_counts = Counter(row["gene"] for row in rows)
    consequence_counts = Counter(row["mutation_type"] for row in rows)
    variant_type_counts = Counter(row["variant_type"] for row in rows)
    sample_counts = Counter(row["sample_id"] for row in rows)
    recurrent = Counter(
        (row["gene"], row["protein_change"])
        for row in rows
        if row["protein_change"] not in (None, "", ".")
    )
    vafs_by_gene: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        if row["variant_allele_fraction"] is not None:
            vafs_by_gene[row["gene"]].append(row["variant_allele_fraction"])

    mutated_samples = len(sample_counts)
    return {
        "total_variants": len(rows),
        "total_study_samples": total_study_samples,
        "mutated_samples_in_panel": mutated_samples,
        "panel_mutated_sample_rate": round(mutated_samples / total_study_samples, 6)
        if total_study_samples
        else None,
        "unique_patients": len({row["patient_id"] for row in rows}),
        "high_impact_variants": sum(bool(row["high_impact"]) for row in rows),
        "gene_counts": dict(gene_counts.most_common()),
        "consequence_counts": dict(consequence_counts.most_common()),
        "variant_type_counts": dict(variant_type_counts.most_common()),
        "sample_panel_mutation_burden": dict(sample_counts.most_common()),
        "recurrent_protein_changes": [
            {"gene": gene, "protein_change": change, "count": count}
            for (gene, change), count in recurrent.most_common(20)
        ],
        "vaf_bootstrap_95ci_by_gene": {
            gene: bootstrap_median_ci(values) for gene, values in sorted(vafs_by_gene.items())
        },
        "pairwise_gene_associations": pairwise_gene_associations(rows, total_study_samples),
    }
