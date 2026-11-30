import os
import tempfile
import unittest

import biom
import numpy as np
import pandas as pd
import qiime2

from q2_eskape._methods import compute_ebi, sensitivity
from q2_eskape._visualizer import benjamini_hochberg, summarize


class TestVisualizer(unittest.TestCase):
    def setUp(self):
        taxa = {
            "F1": "d__Bacteria; g__Pseudomonas_E; s__Pseudomonas_E aeruginosa",
            "F2": "d__Bacteria; g__Acinetobacter; s__Acinetobacter baumannii",
            "F3": "d__Bacteria; g__Enterobacter; s__",
            "F4": "d__Bacteria; g__Cutibacterium; s__Cutibacterium acnes",
        }
        counts = np.array([
            [300, 250, 280, 10, 5, 0],
            [150, 120, 140, 0, 5, 0],
            [50, 80, 60, 20, 15, 10],
            [500, 550, 520, 970, 975, 990],
        ])
        samples = ["ICU_1", "ICU_2", "ICU_3", "HALL_1", "HALL_2", "HALL_3"]
        self.table = biom.Table(counts, list(taxa), samples)
        self.taxonomy = pd.DataFrame(
            {"Taxon": list(taxa.values()), "Confidence": [0.99, 0.98, 0.90, 0.99]},
            index=pd.Index(list(taxa), name="Feature ID"),
        )
        self.metadata = qiime2.Metadata(
            pd.DataFrame(
                {
                    "zone": ["ICU", "ICU", "ICU", "Hall", "Hall", "Hall"],
                    "site": ["S1", "S2", "S3", "S4", "S5", "S6"],
                    "three_grp": ["A", "A", "B", "B", "C", "C"],
                },
                index=pd.Index(samples, name="sample-id"),
            )
        )
        self.indices, self.profile, self.mapping = compute_ebi(self.table, self.taxonomy)
        self.sens = sensitivity(self.table, self.taxonomy)

    def test_benjamini_hochberg(self):
        q = benjamini_hochberg([0.01, 0.04, 0.03, 0.50])
        self.assertAlmostEqual(q[0], 0.04, places=9)
        self.assertAlmostEqual(q[2], 0.0533333333, places=6)
        self.assertAlmostEqual(q[1], 0.0533333333, places=6)
        self.assertAlmostEqual(q[3], 0.50, places=9)

    def test_summarize_without_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            summarize(tmp, self.indices, self.profile, self.mapping)
            self.assertTrue(os.path.isfile(os.path.join(tmp, "index.html")))
            self.assertTrue(os.path.isfile(os.path.join(tmp, "js", "vega-lite.min.js")))
            self.assertTrue(os.path.isfile(os.path.join(tmp, "css", "style.css")))
            self.assertTrue(os.path.isfile(os.path.join(tmp, "data", "ebi_indices.tsv")))
            self.assertTrue(os.path.isfile(os.path.join(tmp, "data", "eskape_profile.tsv")))
            self.assertTrue(os.path.isfile(os.path.join(tmp, "data", "eskape_mapping.tsv")))

    def test_summarize_two_groups_and_sensitivity(self):
        with tempfile.TemporaryDirectory() as tmp:
            summarize(
                tmp,
                self.indices,
                self.profile,
                mapping=self.mapping,
                sensitivity_table=self.sens,
                metadata=self.metadata,
                group_column="zone",
                subject_column="site",
            )
            html = open(os.path.join(tmp, "index.html"), encoding="utf-8").read()
            self.assertIn("Mann-Whitney U", html)
            self.assertIn("Sensitivity to genus attenuation factor", html)
            self.assertTrue(os.path.isfile(os.path.join(tmp, "data", "ebi_sensitivity.tsv")))

    def test_summarize_three_groups_kruskal(self):
        with tempfile.TemporaryDirectory() as tmp:
            summarize(
                tmp,
                self.indices,
                self.profile,
                metadata=self.metadata,
                group_column="three_grp",
            )
            html = open(os.path.join(tmp, "index.html"), encoding="utf-8").read()
            self.assertIn("Kruskal-Wallis", html)

    def test_summarize_invalid_arguments(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                summarize(tmp, self.indices, self.profile, group_column="zone")
            with self.assertRaises(ValueError):
                summarize(
                    tmp,
                    self.indices,
                    self.profile,
                    metadata=self.metadata,
                    subject_column="site",
                )
            with self.assertRaises(ValueError):
                summarize(
                    tmp,
                    self.indices,
                    self.profile,
                    metadata=self.metadata,
                    group_column="nonexistent",
                )


if __name__ == "__main__":
    unittest.main()
