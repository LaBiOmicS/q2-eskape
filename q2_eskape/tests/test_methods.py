import unittest
import warnings

import biom
import numpy as np
import pandas as pd

from q2_eskape._methods import (
    compute_ebi,
    load_weights_reference,
    parse_taxonomy_string,
    sensitivity,
)


class TestTaxonomyParsing(unittest.TestCase):
    def test_gtdb_and_greengenes2_suffixes(self):
        g, s = parse_taxonomy_string(
            "d__Bacteria; p__Pseudomonadota; g__Pseudomonas_E; s__Pseudomonas_E aeruginosa"
        )
        self.assertEqual(g, "Pseudomonas")
        self.assertEqual(s, "Pseudomonas aeruginosa")

        g, s = parse_taxonomy_string(
            "d__Bacteria; p__Bacillota; g__Enterococcus_B; s__Enterococcus_B faecium_A"
        )
        self.assertEqual(g, "Enterococcus")
        self.assertEqual(s, "Enterococcus faecium")

    def test_silva_and_legacy_silva_prefixes(self):
        g, s = parse_taxonomy_string(
            "d__Bacteria; p__Proteobacteria; g__Escherichia-Shigella; s__"
        )
        self.assertEqual(g, "Escherichia-Shigella")
        self.assertIsNone(s)

        g, s = parse_taxonomy_string(
            "D_0__Bacteria;D_1__Proteobacteria;D_2__Gammaproteobacteria;"
            "D_3__Pseudomonadales;D_4__Pseudomonadaceae;D_5__Pseudomonas;"
            "D_6__Pseudomonas aeruginosa"
        )
        self.assertEqual(g, "Pseudomonas")
        self.assertEqual(s, "Pseudomonas aeruginosa")

    def test_greengenes_epithet_only_and_rdp_unprefixed(self):
        g, s = parse_taxonomy_string(
            "k__Bacteria; p__Proteobacteria; g__Acinetobacter; s__baumannii"
        )
        self.assertEqual(g, "Acinetobacter")
        self.assertEqual(s, "Acinetobacter baumannii")

        g, s = parse_taxonomy_string(
            "Bacteria;Firmicutes;Bacilli;Staphylococcales;Staphylococcaceae;"
            "Staphylococcus;Staphylococcus aureus"
        )
        self.assertEqual(g, "Staphylococcus")
        self.assertEqual(s, "Staphylococcus aureus")

    def test_placeholders_downgrade_to_genus(self):
        for tax in [
            "d__Bacteria; g__Pseudomonas; s__uncultured_bacterium",
            "d__Bacteria; g__Pseudomonas; s__Pseudomonas_sp.",
            "d__Bacteria; g__Pseudomonas; s__Pseudomonas sp. strain12",
            "d__Bacteria; g__Pseudomonas; s__metagenome",
        ]:
            g, s = parse_taxonomy_string(tax)
            self.assertEqual(g, "Pseudomonas", tax)
            self.assertIsNone(s, tax)

    def test_multispecies_slash_labels(self):
        g, s = parse_taxonomy_string(
            "d__Bacteria; g__Klebsiella; s__Klebsiella_pneumoniae/variicola"
        )
        self.assertEqual(g, "Klebsiella")
        self.assertEqual(s, "Klebsiella pneumoniae/Klebsiella variicola")

        g, s = parse_taxonomy_string(
            "d__Bacteria; g__Staphylococcus; s__Staphylococcus aureus/epidermidis"
        )
        self.assertEqual(g, "Staphylococcus")
        self.assertEqual(s, "Staphylococcus aureus/Staphylococcus epidermidis")


class TestComputeEBI(unittest.TestCase):
    def setUp(self):
        # Verify built-in reference weights match AMR v3.1.0.9031 / EUCAST v1.2
        ref = load_weights_reference()
        self.ref_map = {
            (r["taxon"], r["level"]): (int(r["weight_classes"]), int(r["weight_agents"]))
            for _, r in ref.iterrows()
        }

    def test_builtin_eucast_weights_values(self):
        self.assertEqual(self.ref_map[("Pseudomonas aeruginosa", "species")][0], 18)
        self.assertEqual(self.ref_map[("Acinetobacter baumannii", "species")][0], 18)
        self.assertEqual(self.ref_map[("Enterococcus faecium", "species")][0], 16)
        self.assertEqual(self.ref_map[("Enterobacter cloacae", "species")][0], 12)
        self.assertEqual(self.ref_map[("Klebsiella pneumoniae", "species")][0], 10)
        self.assertEqual(self.ref_map[("Escherichia coli", "species")][0], 9)
        self.assertEqual(self.ref_map[("Staphylococcus aureus", "species")][0], 5)
        # Genus conservative consensus
        self.assertEqual(self.ref_map[("Pseudomonas", "genus")][0], 11)
        self.assertEqual(self.ref_map[("Acinetobacter", "genus")][0], 11)
        self.assertEqual(self.ref_map[("Enterobacter", "genus")][0], 9)
        self.assertEqual(self.ref_map[("Klebsiella", "genus")][0], 9)
        self.assertEqual(self.ref_map[("Enterococcus", "genus")][0], 4)
        self.assertEqual(self.ref_map[("Staphylococcus", "genus")][0], 4)

    def test_exact_mathematical_calculation(self):
        """Hand-verified calculation of EBI, EBI_normalized, decomposition, and QC."""
        taxa = {
            # P=18, w=1.0 -> 18
            "F_pa": "d__Bacteria; g__Pseudomonas_E; s__Pseudomonas_E aeruginosa",
            # P=10, w=1.0 -> 10
            "F_kp": "d__Bacteria; g__Klebsiella; s__Klebsiella pneumoniae",
            # P=11, w=0.5 -> 5.5
            "F_pg": "d__Bacteria; g__Pseudomonas; s__",
            # non-target congener
            "F_se": "d__Bacteria; g__Staphylococcus; s__Staphylococcus epidermidis",
            # ESKAPEE only
            "F_ec": "d__Bacteria; g__Escherichia-Shigella; s__",
            # non-eskape
            "F_cm": "d__Bacteria; g__Cutibacterium; s__Cutibacterium acnes",
        }
        # S1: depth = 1000 -> 200 F_pa (0.2), 100 F_kp (0.1), 100 F_pg (0.1),
        #                     100 F_se (0.1), 100 F_ec (0.1), 400 F_cm (0.4)
        # S2: depth = 500 -> 0 ESKAPE, 500 F_cm
        counts = np.array([
            [200, 0],
            [100, 0],
            [100, 0],
            [100, 0],
            [100, 0],
            [400, 500],
        ])
        table = biom.Table(counts, list(taxa), ["S1", "S2"])
        tax_df = pd.DataFrame(
            {"Taxon": list(taxa.values()), "Confidence": [0.99] * len(taxa)},
            index=pd.Index(list(taxa), name="Feature ID"),
        )

        indices, profile, mapping = compute_ebi(table, tax_df)

        # Expected S1:
        # EBI_species = 0.2 * 18 + 0.1 * 10 = 3.6 + 1.0 = 4.6
        # EBI_genus   = 0.1 * 11 * 0.5 = 0.55
        # EBI_total   = 5.15
        # EBI_norm    = 5.15 / 18.0
        # eskape_abund = 0.4 (F_pa + F_kp + F_pg; F_se and F_ec excluded)
        self.assertAlmostEqual(indices.loc["S1", "EBI_species"], 4.6, places=9)
        self.assertAlmostEqual(indices.loc["S1", "EBI_genus"], 0.55, places=9)
        self.assertAlmostEqual(indices.loc["S1", "EBI"], 5.15, places=9)
        self.assertAlmostEqual(indices.loc["S1", "EBI_normalized"], 5.15 / 18.0, places=9)
        self.assertAlmostEqual(indices.loc["S1", "eskape_abundance"], 0.4, places=9)
        self.assertAlmostEqual(indices.loc["S1", "mean_intrinsic_weight"], 5.15 / 0.4, places=9)
        self.assertEqual(indices.loc["S1", "eskape_richness"], 2.0)
        self.assertEqual(indices.loc["S1", "eskape_asv_count"], 3.0)
        self.assertAlmostEqual(indices.loc["S1", "qc_depth"], 1000.0)
        self.assertAlmostEqual(indices.loc["S1", "qc_eskape_reads"], 400.0)
        self.assertAlmostEqual(indices.loc["S1", "qc_eskape_species_fraction"], 0.75, places=9)
        self.assertAlmostEqual(indices.loc["S1", "qc_congener_fraction"], 0.1, places=9)

        # Profile decomposition sums exactly to total EBI
        ebi_cols = [c for c in profile.columns if c.endswith("_ebi")]
        self.assertAlmostEqual(profile.loc["S1", ebi_cols].sum(), 5.15, places=9)
        self.assertAlmostEqual(profile.loc["S1", "Pseudomonas_aeruginosa_ebi"], 4.15, places=9)
        self.assertAlmostEqual(profile.loc["S1", "Klebsiella_pneumoniae_ebi"], 1.0, places=9)
        self.assertAlmostEqual(
            profile.loc["S1", "Pseudomonas_aeruginosa_species_frac"], 200.0 / 300.0, places=9
        )

        # S2 has zero ESKAPE reads
        self.assertAlmostEqual(indices.loc["S2", "EBI"], 0.0)
        self.assertEqual(indices.loc["S2", "eskape_richness"], 0.0)
        self.assertTrue(pd.isna(indices.loc["S2", "mean_intrinsic_weight"]))
        self.assertTrue(pd.isna(indices.loc["S2", "qc_eskape_species_fraction"]))

        # Audit mapping checks
        self.assertEqual(mapping.loc["F_se", "Resolution"], "non-target-congener")
        self.assertEqual(mapping.loc["F_ec", "Resolution"], "non-eskape")

        # ESKAPEE mode includes Escherichia-Shigella (genus P=9, w=0.5 -> +0.1 * 4.5 = +0.45)
        idx_ee, prof_ee, map_ee = compute_ebi(table, tax_df, include_ecoli=True)
        self.assertAlmostEqual(idx_ee.loc["S1", "EBI"], 5.15 + 0.45, places=9)
        self.assertEqual(map_ee.loc["F_ec", "ESKAPE_Group"], "Escherichia_coli")
        self.assertEqual(map_ee.loc["F_ec", "Resolution"], "genus")
        self.assertIn("Escherichia_coli_ebi", prof_ee.columns)

    def test_enterobacter_and_species_complexes_and_multispecies(self):
        taxa = {
            "F_eh": "d__Bacteria; g__Enterobacter; s__Enterobacter hormaechei",
            "F_es": "d__Bacteria; g__Enterobacter; s__Enterobacter soli",
            "F_eg": "d__Bacteria; g__Enterobacter; s__",
            "F_kv": "d__Bacteria; g__Klebsiella; s__Klebsiella pneumoniae/variicola",
            "F_sa_amb": "d__Bacteria; g__Staphylococcus; s__Staphylococcus aureus/epidermidis",
        }
        counts = np.array([[100], [100], [100], [100], [100]])  # depth = 500, each A_i = 0.2
        table = biom.Table(counts, list(taxa), ["S1"])
        tax_df = pd.DataFrame(
            {"Taxon": list(taxa.values())},
            index=pd.Index(list(taxa), name="Feature ID"),
        )

        # Default: species complexes enabled, genus_weight=0.5
        idx, _, m = compute_ebi(table, tax_df)
        self.assertEqual(m.loc["F_eh", "Resolution"], "species")
        self.assertEqual(m.loc["F_eh", "P_EUCAST"], 12.0)
        self.assertEqual(m.loc["F_es", "Resolution"], "genus")  # non-cloacae Enterobacter
        self.assertEqual(m.loc["F_es", "P_EUCAST"], 9.0)
        self.assertEqual(m.loc["F_kv", "Resolution"], "species")  # concordant complex
        self.assertEqual(m.loc["F_sa_amb", "Resolution"], "genus")  # ambiguous -> genus
        self.assertEqual(m.loc["F_sa_amb", "P_EUCAST"], 4.0)

        # Override enterobacter_genus_weight = 1.0
        _, _, m2 = compute_ebi(table, tax_df, enterobacter_genus_weight=1.0)
        self.assertEqual(m2.loc["F_eg", "w_res"], 1.0)
        self.assertEqual(m2.loc["F_eg", "Effective_Weight"], 9.0)
        self.assertEqual(m2.loc["F_sa_amb", "w_res"], 0.5)

        # Disable species complexes: E. hormaechei falls back to Enterobacter genus
        _, _, m3 = compute_ebi(table, tax_df, include_species_complexes=False)
        self.assertEqual(m3.loc["F_eh", "Resolution"], "genus")
        self.assertEqual(m3.loc["F_kv", "Resolution"], "genus")

    def test_confidence_filter_weight_basis_and_custom_weights(self):
        taxa = {
            "F1": "d__Bacteria; g__Pseudomonas; s__Pseudomonas aeruginosa",
            "F2": "d__Bacteria; g__Enterococcus; s__Enterococcus faecium",
        }
        table = biom.Table(np.array([[50], [50]]), ["F1", "F2"], ["S1"])
        tax_df = pd.DataFrame(
            {"Taxon": list(taxa.values()), "Confidence": [0.95, 0.60]},
            index=pd.Index(["F1", "F2"], name="Feature ID"),
        )

        # Filter out F2 (conf 0.60 < 0.80)
        idx, _, m = compute_ebi(table, tax_df, min_confidence=0.80)
        self.assertEqual(m.loc["F2", "Resolution"], "low-confidence")
        self.assertAlmostEqual(idx.loc["S1", "EBI"], 0.5 * 18.0, places=9)
        self.assertAlmostEqual(idx.loc["S1", "qc_low_confidence_fraction"], 0.5, places=9)

        # weight_basis='agents'
        idx_ag, _, _ = compute_ebi(table, tax_df, weight_basis="agents")
        self.assertAlmostEqual(idx_ag.loc["S1", "EBI"], 0.5 * 104 + 0.5 * 174, places=9)

        # Custom weights override P. aeruginosa to weight=30
        cw = pd.DataFrame(
            {
                "eskape_group": ["Pseudomonas_aeruginosa"],
                "taxon": ["Pseudomonas aeruginosa"],
                "level": ["species"],
                "weight": [30.0],
            }
        )
        idx_cw, _, m_cw = compute_ebi(table, tax_df, custom_weights=cw)
        self.assertEqual(m_cw.loc["F1", "P_EUCAST"], 30.0)
        self.assertAlmostEqual(idx_cw.loc["S1", "EBI"], 0.5 * 30.0 + 0.5 * 16.0, places=9)

    def test_zero_depth_sample_and_missing_taxonomy_warning(self):
        table = biom.Table(np.array([[100, 0], [50, 0]]), ["F1", "F_missing"], ["S1", "S_empty"])
        tax_df = pd.DataFrame(
            {"Taxon": ["d__Bacteria; g__Pseudomonas; s__Pseudomonas aeruginosa"]},
            index=pd.Index(["F1"], name="Feature ID"),
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            idx, prof, m = compute_ebi(table, tax_df)
        self.assertGreaterEqual(len(caught), 2)
        self.assertTrue(pd.isna(idx.loc["S_empty", "EBI"]))
        self.assertEqual(idx.loc["S_empty", "qc_depth"], 0.0)
        self.assertEqual(m.loc["F_missing", "Resolution"], "unassigned")
        self.assertTrue(pd.isna(prof.loc["S_empty", "Pseudomonas_aeruginosa_ebi"]))

    def test_negative_counts_raises(self):
        table = biom.Table(np.array([[-5], [10]]), ["F1", "F2"], ["S1"])
        tax_df = pd.DataFrame(
            {"Taxon": ["d__Bacteria; g__Pseudomonas", "d__Bacteria; g__Bacillus"]},
            index=pd.Index(["F1", "F2"], name="Feature ID"),
        )
        with self.assertRaisesRegex(ValueError, "negative"):
            compute_ebi(table, tax_df)

    def test_sensitivity_analysis(self):
        taxa = {
            "F1": "d__Bacteria; g__Pseudomonas; s__Pseudomonas aeruginosa",
            "F2": "d__Bacteria; g__Pseudomonas; s__",
            "F3": "d__Bacteria; g__Cutibacterium; s__Cutibacterium acnes",
        }
        # S1 dominated by species-level P. aeruginosa; S2 dominated by genus-level Pseudomonas
        counts = np.array([
            [100, 10],
            [0, 300],
            [900, 690],
        ])
        table = biom.Table(counts, list(taxa), ["S1", "S2"])
        tax_df = pd.DataFrame(
            {"Taxon": list(taxa.values())},
            index=pd.Index(list(taxa), name="Feature ID"),
        )

        sens = sensitivity(table, tax_df, grid="0.0,0.5,1.0")
        self.assertEqual(list(sens.index), ["S1", "S2"])
        # S1 has no genus reads -> invariant across grid
        self.assertAlmostEqual(sens.loc["S1", "EBI_w0.00"], 1.8, places=9)
        self.assertAlmostEqual(sens.loc["S1", "EBI_w1.00"], 1.8, places=9)
        self.assertAlmostEqual(sens.loc["S1", "EBI_range"], 0.0, places=9)
        # S2: w=0 -> 0.01*18 = 0.18; w=0.5 -> 0.18 + 0.3*11*0.5 = 1.83; w=1 -> 0.18 + 3.3 = 3.48
        self.assertAlmostEqual(sens.loc["S2", "EBI_w0.00"], 0.18, places=9)
        self.assertAlmostEqual(sens.loc["S2", "EBI_w0.50"], 1.83, places=9)
        self.assertAlmostEqual(sens.loc["S2", "EBI_w1.00"], 3.48, places=9)
        self.assertAlmostEqual(sens.loc["S2", "EBI_range"], 3.3, places=9)
        # Rank flips between w=0.0 (S1 #1, S2 #2) and w=1.0 (S2 #1, S1 #2)
        self.assertEqual(sens.loc["S2", "max_rank_shift"], 1.0)

        with self.assertRaises(ValueError):
            sensitivity(table, tax_df, grid="0.5")
        with self.assertRaises(ValueError):
            sensitivity(table, tax_df, grid="-0.1,0.5")


if __name__ == "__main__":
    unittest.main()
