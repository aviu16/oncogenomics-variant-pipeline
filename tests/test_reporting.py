import tempfile
import unittest
from pathlib import Path

from oncogenomics.reporting import write_dashboard


class ReportingTests(unittest.TestCase):
    def test_dashboard_contains_summary_and_accessible_images(self):
        summary = {
            "total_study_samples": 10,
            "total_variants": 4,
            "panel_mutated_sample_rate": 0.3,
            "high_impact_variants": 1,
            "gene_counts": {"TP53": 4},
            "recurrent_protein_changes": [
                {"gene": "TP53", "protein_change": "R175H", "count": 2}
            ],
            "pairwise_gene_associations": [],
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "index.html"
            write_dashboard(path, "demo", ["TP53"], summary)
            content = path.read_text(encoding="utf-8")
        self.assertIn("OncoVariant", content)
        self.assertIn("alt=\"Mutation records by gene\"", content)
        self.assertIn("R175H", content)


if __name__ == "__main__":
    unittest.main()
