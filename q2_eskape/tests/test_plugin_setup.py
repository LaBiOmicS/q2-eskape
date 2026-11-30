import unittest

from qiime2.plugin.testing import TestPluginBase


class TestPluginSetup(TestPluginBase):
    package = "q2_eskape.tests"

    def test_plugin_name(self):
        self.assertEqual(self.plugin.name, "eskape")

    def test_actions_registered(self):
        self.assertIn("compute_ebi", self.plugin.methods)
        self.assertIn("sensitivity", self.plugin.methods)
        self.assertIn("summarize", self.plugin.visualizers)

    def test_formats_registered(self):
        for fmt in [
            "EskapeIndicesDirectoryFormat",
            "EskapeProfileDirectoryFormat",
            "EskapeMappingDirectoryFormat",
            "EskapeSensitivityDirectoryFormat",
            "EucastWeightsDirectoryFormat",
        ]:
            self.assertIn(fmt, self.plugin.formats)

    def test_compute_ebi_signature(self):
        sig = self.plugin.methods["compute_ebi"].signature
        for param in (
            "genus_weight",
            "enterobacter_genus_weight",
            "min_confidence",
            "include_ecoli",
            "include_species_complexes",
            "weight_basis",
        ):
            self.assertIn(param, sig.parameters)
        self.assertEqual(str(sig.inputs["custom_weights"].qiime_type), "EucastWeights")
        self.assertEqual(
            str(sig.outputs["indices"].qiime_type), "SampleData[EskapeIndices]"
        )
        self.assertEqual(
            str(sig.outputs["profile"].qiime_type), "SampleData[EskapeProfile]"
        )
        self.assertEqual(
            str(sig.outputs["mapping"].qiime_type), "FeatureData[EskapeMapping]"
        )

    def test_sensitivity_signature(self):
        sig = self.plugin.methods["sensitivity"].signature
        self.assertIn("grid", sig.parameters)
        self.assertEqual(
            str(sig.outputs["sensitivity_table"].qiime_type),
            "SampleData[EskapeSensitivity]",
        )

    def test_summarize_signature(self):
        sig = self.plugin.visualizers["summarize"].signature
        self.assertIn("group_column", sig.parameters)
        self.assertIn("subject_column", sig.parameters)
        self.assertIn("sensitivity_table", sig.inputs)


if __name__ == "__main__":
    unittest.main()
