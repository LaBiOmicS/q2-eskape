"""Usage examples for q2-eskape actions (qiime2.plugin.usage).

The synthetic built-environment dataset represents six hospital and public
surface swabs (three ICU surfaces, three public hall surfaces) with mixed
species- and genus-level 16S rRNA classifications across SILVA and GTDB styles.
"""
import biom
import numpy as np
import pandas as pd
import qiime2

TAXA = {
    "ASV1": "d__Bacteria; p__Pseudomonadota; g__Pseudomonas_E; s__Pseudomonas_E aeruginosa",
    "ASV2": "d__Bacteria; p__Pseudomonadota; g__Acinetobacter; s__Acinetobacter baumannii",
    "ASV3": "d__Bacteria; p__Pseudomonadota; g__Klebsiella; s__Klebsiella pneumoniae",
    "ASV4": "d__Bacteria; p__Bacillota; g__Enterococcus_B; s__Enterococcus_B faecium",
    "ASV5": "d__Bacteria; p__Bacillota; g__Staphylococcus; s__Staphylococcus aureus",
    "ASV6": "d__Bacteria; p__Pseudomonadota; g__Enterobacter; s__",
    "ASV7": "d__Bacteria; p__Pseudomonadota; g__Pseudomonas; s__uncultured_bacterium",
    "ASV8": "d__Bacteria; p__Bacillota; g__Staphylococcus; s__Staphylococcus epidermidis",
    "ASV9": "d__Bacteria; p__Pseudomonadota; g__Escherichia-Shigella; s__",
    "ASV10": "d__Bacteria; p__Actinomycetota; g__Cutibacterium; s__Cutibacterium acnes",
}

# features x samples: ICU_1..3 (high ESKAPE) vs HALL_1..3 (low ESKAPE)
COUNTS = np.array([
    [350, 280, 410, 10, 5, 0],     # P. aeruginosa (species, P=18, w=1.0)
    [220, 190, 250, 0, 5, 0],      # A. baumannii (species, P=18, w=1.0)
    [150, 120, 100, 20, 15, 10],   # K. pneumoniae (species, P=10, w=1.0)
    [80, 90, 60, 5, 0, 0],         # E. faecium (species, P=16, w=1.0)
    [60, 70, 50, 40, 35, 30],      # S. aureus (species, P=5, w=1.0)
    [100, 80, 110, 15, 10, 5],     # Enterobacter spp. (genus, P=9, w=0.5)
    [90, 110, 70, 25, 20, 15],     # Pseudomonas spp. (genus, P=11, w=0.5)
    [150, 140, 160, 300, 350, 280],  # S. epidermidis (non-target congener)
    [40, 50, 30, 30, 25, 20],      # Escherichia-Shigella (ESKAPEE only)
    [760, 870, 760, 1555, 1535, 1640],  # C. acnes (commensal non-ESKAPE)
])

SAMPLES = ["ICU_1", "ICU_2", "ICU_3", "HALL_1", "HALL_2", "HALL_3"]


def _table_factory():
    return qiime2.Artifact.import_data(
        "FeatureTable[Frequency]",
        biom.Table(COUNTS, list(TAXA), SAMPLES),
    )


def _taxonomy_factory():
    df = pd.DataFrame(
        {
            "Taxon": list(TAXA.values()),
            "Confidence": [0.99, 0.98, 0.97, 0.96, 0.95, 0.92, 0.88, 0.99, 0.91, 0.99],
        },
        index=pd.Index(list(TAXA), name="Feature ID"),
    )
    return qiime2.Artifact.import_data("FeatureData[Taxonomy]", df)


def _metadata_factory():
    df = pd.DataFrame(
        {
            "zone": ["ICU", "ICU", "ICU", "Hall", "Hall", "Hall"],
            "surface": ["bedrail", "monitor", "sink", "bench", "door", "kiosk"],
        },
        index=pd.Index(SAMPLES, name="sample-id"),
    )
    return qiime2.Metadata(df)


def _run_compute(use, table=None, taxonomy=None, **params):
    if table is None:
        table = use.init_artifact("feature_table", _table_factory)
    if taxonomy is None:
        taxonomy = use.init_artifact("taxonomy", _taxonomy_factory)
    return use.action(
        use.UsageAction("eskape", "compute_ebi"),
        use.UsageInputs(table=table, taxonomy=taxonomy, **params),
        use.UsageOutputNames(
            indices="ebi_indices",
            profile="eskape_profile",
            mapping="eskape_mapping",
        ),
    )


def compute_ebi_basic(use):
    indices, profile, mapping = _run_compute(use)
    indices.assert_output_type("SampleData[EskapeIndices]")
    profile.assert_output_type("SampleData[EskapeProfile]")
    mapping.assert_output_type("FeatureData[EskapeMapping]")


def compute_ebi_eskapee(use):
    indices, profile, mapping = _run_compute(
        use,
        include_ecoli=True,
        min_confidence=0.85,
        genus_weight=0.5,
    )
    indices.assert_output_type("SampleData[EskapeIndices]")


def sensitivity_basic(use):
    table = use.init_artifact("feature_table", _table_factory)
    taxonomy = use.init_artifact("taxonomy", _taxonomy_factory)
    sens, = use.action(
        use.UsageAction("eskape", "sensitivity"),
        use.UsageInputs(
            table=table,
            taxonomy=taxonomy,
            grid="0.0,0.25,0.5,0.75,1.0",
        ),
        use.UsageOutputNames(sensitivity_table="ebi_sensitivity"),
    )
    sens.assert_output_type("SampleData[EskapeSensitivity]")


def summarize_by_zone(use):
    table = use.init_artifact("feature_table", _table_factory)
    taxonomy = use.init_artifact("taxonomy", _taxonomy_factory)
    indices, profile, mapping = _run_compute(use, table=table, taxonomy=taxonomy)
    sens, = use.action(
        use.UsageAction("eskape", "sensitivity"),
        use.UsageInputs(table=table, taxonomy=taxonomy),
        use.UsageOutputNames(sensitivity_table="ebi_sensitivity"),
    )
    metadata = use.init_metadata("metadata", _metadata_factory)
    viz, = use.action(
        use.UsageAction("eskape", "summarize"),
        use.UsageInputs(
            indices=indices,
            profile=profile,
            mapping=mapping,
            sensitivity_table=sens,
            metadata=metadata,
            group_column="zone",
        ),
        use.UsageOutputNames(visualization="ebi_summary"),
    )
    viz.assert_output_type("Visualization")
