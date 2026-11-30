import pandas as pd
import qiime2

from .plugin_setup import plugin
from ._format import (
    EskapeIndicesFormat,
    EskapeProfileFormat,
    EskapeMappingFormat,
    EskapeSensitivityFormat,
    EucastWeightsFormat,
)


@plugin.register_transformer
def _1(fmt: EskapeIndicesFormat) -> pd.DataFrame:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "sample-id"
    return df


@plugin.register_transformer
def _2(df: pd.DataFrame) -> EskapeIndicesFormat:
    fmt = EskapeIndicesFormat()
    with fmt.open() as fh:
        df.to_csv(fh, sep="\t", index_label="sample-id")
    return fmt


@plugin.register_transformer
def _3(fmt: EskapeIndicesFormat) -> qiime2.Metadata:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "sample-id"
    return qiime2.Metadata(df)


@plugin.register_transformer
def _4(fmt: EskapeProfileFormat) -> pd.DataFrame:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "sample-id"
    return df


@plugin.register_transformer
def _5(df: pd.DataFrame) -> EskapeProfileFormat:
    fmt = EskapeProfileFormat()
    with fmt.open() as fh:
        df.to_csv(fh, sep="\t", index_label="sample-id")
    return fmt


@plugin.register_transformer
def _6(fmt: EskapeProfileFormat) -> qiime2.Metadata:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "sample-id"
    return qiime2.Metadata(df)


@plugin.register_transformer
def _7(fmt: EskapeMappingFormat) -> pd.DataFrame:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "Feature ID"
    return df


@plugin.register_transformer
def _8(df: pd.DataFrame) -> EskapeMappingFormat:
    fmt = EskapeMappingFormat()
    with fmt.open() as fh:
        df.to_csv(fh, sep="\t", index_label="Feature ID")
    return fmt


@plugin.register_transformer
def _9(fmt: EskapeMappingFormat) -> qiime2.Metadata:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "Feature ID"
    return qiime2.Metadata(df)


@plugin.register_transformer
def _10(fmt: EskapeSensitivityFormat) -> pd.DataFrame:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "sample-id"
    return df


@plugin.register_transformer
def _11(df: pd.DataFrame) -> EskapeSensitivityFormat:
    fmt = EskapeSensitivityFormat()
    with fmt.open() as fh:
        df.to_csv(fh, sep="\t", index_label="sample-id")
    return fmt


@plugin.register_transformer
def _12(fmt: EskapeSensitivityFormat) -> qiime2.Metadata:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0, dtype={0: str})
    df.index = df.index.astype(str)
    df.index.name = "sample-id"
    return qiime2.Metadata(df)


@plugin.register_transformer
def _13(fmt: EucastWeightsFormat) -> pd.DataFrame:
    with fmt.open() as fh:
        df = pd.read_csv(fh, sep="\t", dtype=str, skip_blank_lines=True)
    df.columns = [c.strip() for c in df.columns]
    for col in ("eskape_group", "taxon", "level"):
        df[col] = df[col].str.strip()
    df["weight"] = pd.to_numeric(df["weight"], errors="raise")
    return df


@plugin.register_transformer
def _14(df: pd.DataFrame) -> EucastWeightsFormat:
    fmt = EucastWeightsFormat()
    with fmt.open() as fh:
        df.to_csv(fh, sep="\t", index=False)
    return fmt
