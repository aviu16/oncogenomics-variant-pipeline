import unittest

from oncogenomics.analysis import (
    bootstrap_median_ci,
    fisher_exact_two_sided,
    normalize_mutations,
    pairwise_gene_associations,
    summarize,
)


RAW = [
    {
        "studyId": "demo",
        "sampleId": "S1",
        "patientId": "P1",
        "entrezGeneId": 7157,
        "gene": {"hugoGeneSymbol": "TP53", "entrezGeneId": 7157},
        "chr": "17",
        "startPosition": 100,
        "referenceAllele": "C",
        "variantAllele": "T",
        "variantType": "SNP",
        "mutationType": "Missense_Mutation",
        "proteinChange": "R175H",
        "tumorAltCount": 30,
        "tumorRefCount": 70,
    },
    {
        "studyId": "demo",
        "sampleId": "S2",
        "patientId": "P2",
        "entrezGeneId": 7157,
        "gene": {"hugoGeneSymbol": "TP53", "entrezGeneId": 7157},
        "chr": "17",
        "startPosition": 200,
        "referenceAllele": "G",
        "variantAllele": "A",
        "variantType": "SNP",
        "mutationType": "Nonsense_Mutation",
        "proteinChange": "R213*",
        "tumorAltCount": 20,
        "tumorRefCount": 20,
    },
]


class AnalysisTests(unittest.TestCase):
    def test_normalization_calculates_vaf_and_high_impact(self):
        rows = normalize_mutations(RAW)
        self.assertEqual(rows[0]["variant_allele_fraction"], 0.3)
        self.assertFalse(rows[0]["high_impact"])
        self.assertTrue(rows[1]["high_impact"])

    def test_summary_counts_samples_and_variants(self):
        summary = summarize(normalize_mutations(RAW), total_study_samples=4)
        self.assertEqual(summary["total_variants"], 2)
        self.assertEqual(summary["mutated_samples_in_panel"], 2)
        self.assertEqual(summary["panel_mutated_sample_rate"], 0.5)
        self.assertEqual(summary["gene_counts"], {"TP53": 2})
        self.assertEqual(summary["high_impact_variants"], 1)

    def test_bootstrap_is_deterministic(self):
        first = bootstrap_median_ci([0.1, 0.2, 0.3], iterations=200)
        second = bootstrap_median_ci([0.1, 0.2, 0.3], iterations=200)
        self.assertEqual(first, second)

    def test_fisher_exact_detects_strong_association(self):
        p_value = fisher_exact_two_sided(20, 1, 1, 20)
        self.assertLess(p_value, 0.001)

    def test_pairwise_association_has_fdr_and_direction(self):
        rows = normalize_mutations(RAW)
        rows.append({**rows[0], "sample_id": "S1", "gene": "PIK3CA"})
        associations = pairwise_gene_associations(rows, total_study_samples=4)
        self.assertEqual(len(associations), 1)
        self.assertIn("q_value", associations[0])
        self.assertIn(associations[0]["direction"], {"co-occurrence", "mutual-exclusion"})


if __name__ == "__main__":
    unittest.main()
