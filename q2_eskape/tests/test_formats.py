import os
import tempfile
import unittest

import pandas as pd
import qiime2
from qiime2.plugin import ValidationError
from qiime2.plugin.testing import TestPluginBase

from q2_eskape._format import (
    EskapeIndicesFormat,
    EskapeMappingFormat,
    EskapeProfileFormat,
    EskapeSensitivityFormat,
    EucastWeightsFormat,
)


class TestFormatsAndTransformers(TestPluginBase):
    package = "q2_eskape.tests"

    def _write_tmp(self, content):
        fd, path = tempfile.mkstemp(suffix=".tsv")
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(content)
        self.addCleanup(lambda: os.path.exists(path) and os.remove(path))
        return path

    def _transform_path(self, source_format, target_type, path):
        transformer = self.get_transformer(source_format, target_type)
        fmt = source_format(path, mode="r")
        fmt.validate()
        return transformer(fmt)

    def test_indices_format_valid_and_transformers(self):
        path = self._write_tmp(
            "sample-id\tEBI\tEBI_normalized\tmean_intrinsic_weight\n"
            "S1\t2.5\t0.1389\t14.2\n"
            "S2\t0.0\t0.0\t\n"
        )
        fmt = EskapeIndicesFormat(path, mode="r")
        fmt.validate()

        df = self._transform_path(EskapeIndicesFormat, pd.DataFrame, path)
        self.assertEqual(list(df.index), ["S1", "S2"])
        self.assertAlmostEqual(df.loc["S1", "EBI"], 2.5)
        self.assertTrue(pd.isna(df.loc["S2", "mean_intrinsic_weight"]))

        md = self._transform_path(EskapeIndicesFormat, qiime2.Metadata, path)
        self.assertEqual(md.id_count, 2)

        # Round-trip DataFrame -> Format
        t = self.get_transformer(pd.DataFrame, EskapeIndicesFormat)
        out_fmt = t(df)
        out_fmt.validate()

    def test_indices_format_invalid_non_numeric(self):
        path = self._write_tmp("sample-id\tEBI\nS1\tnot_a_number\n")
        fmt = EskapeIndicesFormat(path, mode="r")
        with self.assertRaisesRegex(ValidationError, "non-numeric"):
            fmt.validate()

    def test_indices_format_invalid_ragged(self):
        path = self._write_tmp("sample-id\tEBI\tqc_depth\nS1\t1.0\n")
        fmt = EskapeIndicesFormat(path, mode="r")
        with self.assertRaisesRegex(ValidationError, "fields, expected"):
            fmt.validate()

    def test_indices_format_empty(self):
        path = self._write_tmp("")
        fmt = EskapeIndicesFormat(path, mode="r")
        with self.assertRaisesRegex(ValidationError, "empty"):
            fmt.validate()

    def test_profile_and_sensitivity_transformers(self):
        prof_path = self._write_tmp(
            "sample-id\tPseudomonas_aeruginosa_abundance\tPseudomonas_aeruginosa_ebi\n"
            "S1\t0.2\t3.6\n"
        )
        df = self._transform_path(EskapeProfileFormat, pd.DataFrame, prof_path)
        self.assertAlmostEqual(df.loc["S1", "Pseudomonas_aeruginosa_ebi"], 3.6)
        md = self._transform_path(EskapeProfileFormat, qiime2.Metadata, prof_path)
        self.assertEqual(md.id_count, 1)

        sens_path = self._write_tmp(
            "sample-id\tEBI_w0.00\tEBI_w0.50\tEBI_w1.00\n"
            "S1\t1.0\t1.5\t2.0\n"
        )
        sdf = self._transform_path(EskapeSensitivityFormat, pd.DataFrame, sens_path)
        self.assertAlmostEqual(sdf.loc["S1", "EBI_w1.00"], 2.0)
        smd = self._transform_path(EskapeSensitivityFormat, qiime2.Metadata, sens_path)
        self.assertEqual(smd.id_count, 1)

    def test_mapping_format_valid_and_invalid(self):
        valid = self._write_tmp(
            "Feature ID\tTaxon\tESKAPE_Group\tResolution\tP_EUCAST\tw_res\tEffective_Weight\n"
            "F1\tg__Pseudomonas; s__aeruginosa\tPseudomonas_aeruginosa\tspecies\t18\t1.0\t18\n"
        )
        fmt = EskapeMappingFormat(valid, mode="r")
        fmt.validate()
        md = self._transform_path(EskapeMappingFormat, qiime2.Metadata, valid)
        self.assertEqual(md.id_count, 1)

        missing_col = self._write_tmp("Feature ID\tTaxon\nF1\tg__Pseudomonas\n")
        bad = EskapeMappingFormat(missing_col, mode="r")
        with self.assertRaisesRegex(ValidationError, "missing required column"):
            bad.validate()

    def test_eucast_weights_format_valid_and_invalid(self):
        valid = self._write_tmp(
            "eskape_group\ttaxon\tlevel\tweight\tnote\n"
            "Pseudomonas_aeruginosa\tPseudomonas aeruginosa\tspecies\t20.5\tcustom\n"
        )
        fmt = EucastWeightsFormat(valid, mode="r")
        fmt.validate()
        df = self._transform_path(EucastWeightsFormat, pd.DataFrame, valid)
        self.assertAlmostEqual(df.loc[0, "weight"], 20.5)

        bad_level = self._write_tmp(
            "eskape_group\ttaxon\tlevel\tweight\n"
            "Pseudomonas_aeruginosa\tPseudomonas\tfamily\t10\n"
        )
        with self.assertRaisesRegex(ValidationError, "invalid level"):
            EucastWeightsFormat(bad_level, mode="r").validate()

        neg_weight = self._write_tmp(
            "eskape_group\ttaxon\tlevel\tweight\n"
            "Pseudomonas_aeruginosa\tPseudomonas\tgenus\t-2\n"
        )
        with self.assertRaisesRegex(ValidationError, "non-negative"):
            EucastWeightsFormat(neg_weight, mode="r").validate()


if __name__ == "__main__":
    unittest.main()
