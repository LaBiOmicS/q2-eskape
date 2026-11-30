from qiime2.plugin import (
    Bool,
    Choices,
    Citations,
    Float,
    Metadata,
    Plugin,
    Range,
    Str,
)
from q2_types.feature_table import FeatureTable, Frequency
from q2_types.feature_data import FeatureData, Taxonomy
from q2_types.sample_data import SampleData

from ._version import __version__
from ._type import (
    EskapeIndices,
    EskapeProfile,
    EskapeMapping,
    EskapeSensitivity,
    EucastWeights,
)
from ._format import (
    EskapeIndicesDirectoryFormat,
    EskapeProfileDirectoryFormat,
    EskapeMappingDirectoryFormat,
    EskapeSensitivityDirectoryFormat,
    EucastWeightsDirectoryFormat,
)
from ._methods import WEIGHT_BASES, compute_ebi, sensitivity
from ._visualizer import summarize
from . import _examples as ex

citations = Citations.load("citations.bib", package="q2_eskape")

plugin = Plugin(
    name="eskape",
    version=__version__,
    website="https://github.com/LaBiOmicS/q2-eskape",
    package="q2_eskape",
    citations=[
        citations["rice2008eskape"],
        citations["boucher2009badbugs"],
        citations["eucast2023expected"],
        citations["berends2022amr"],
    ],
    description=(
        "Computes the ESKAPE Burden Index (EBI) from 16S rRNA amplicon data. "
        "Translates taxonomic profiles of the six ESKAPE priority groups "
        "(Enterococcus faecium, Staphylococcus aureus, Klebsiella pneumoniae, "
        "Acinetobacter baumannii, Pseudomonas aeruginosa, and Enterobacter spp.; "
        "optionally extending to ESKAPEE with Escherichia coli) into a "
        "quantitative indicator of structural-pharmacological reservoir burden, "
        "weighted by EUCAST Expected Resistant Phenotypes (extracted via the "
        "R AMR package) and attenuated by taxonomic resolution. Research use "
        "only: EBI reflects intrinsic resistance barriers of taxonomic "
        "reservoirs and is not a clinical susceptibility or diagnostic test."
    ),
    short_description=(
        "ESKAPE Burden Index (EBI) weighted by EUCAST intrinsic resistance for 16S data."
    ),
)

# Register Formats
plugin.register_formats(
    EskapeIndicesDirectoryFormat,
    EskapeProfileDirectoryFormat,
    EskapeMappingDirectoryFormat,
    EskapeSensitivityDirectoryFormat,
    EucastWeightsDirectoryFormat,
)

# Register Semantic Types
plugin.register_semantic_types(
    EskapeIndices,
    EskapeProfile,
    EskapeMapping,
    EskapeSensitivity,
    EucastWeights,
)

# Register Semantic Type to Format Mappings
plugin.register_semantic_type_to_format(
    SampleData[EskapeIndices],
    artifact_format=EskapeIndicesDirectoryFormat,
)
plugin.register_semantic_type_to_format(
    SampleData[EskapeProfile],
    artifact_format=EskapeProfileDirectoryFormat,
)
plugin.register_semantic_type_to_format(
    FeatureData[EskapeMapping],
    artifact_format=EskapeMappingDirectoryFormat,
)
plugin.register_semantic_type_to_format(
    SampleData[EskapeSensitivity],
    artifact_format=EskapeSensitivityDirectoryFormat,
)
plugin.register_semantic_type_to_format(
    EucastWeights,
    artifact_format=EucastWeightsDirectoryFormat,
)

# Register Methods
plugin.methods.register_function(
    function=compute_ebi,
    inputs={
        "table": FeatureTable[Frequency],
        "taxonomy": FeatureData[Taxonomy],
        "custom_weights": EucastWeights,
    },
    parameters={
        "genus_weight": Float % Range(0, 1, inclusive_end=True),
        "enterobacter_genus_weight": Float % Range(0, 1, inclusive_end=True),
        "min_confidence": Float % Range(0, 1, inclusive_end=True),
        "include_ecoli": Bool,
        "include_species_complexes": Bool,
        "weight_basis": Str % Choices(WEIGHT_BASES),
    },
    outputs=[
        ("indices", SampleData[EskapeIndices]),
        ("profile", SampleData[EskapeProfile]),
        ("mapping", FeatureData[EskapeMapping]),
    ],
    input_descriptions={
        "table": (
            "Feature table of raw ASV/OTU read counts. Relative abundances A_i "
            "are computed internally in [0, 1] over each sample's total depth."
        ),
        "taxonomy": (
            "Taxonomic classifications for features (SILVA, Greengenes2, GTDB, "
            "Greengenes 13_8, or RDP formats supported)."
        ),
        "custom_weights": (
            "Optional custom EUCAST intrinsic resistance weight table "
            "(EucastWeights: TSV with columns 'eskape_group', 'taxon', "
            "'level' = species|genus, and 'weight'). Entries add to or "
            "override the built-in EUCAST v1.2 / AMR reference weights."
        ),
    },
    parameter_descriptions={
        "genus_weight": (
            "Taxonomic resolution attenuation factor w_res applied to ESKAPE "
            "features classified only to genus level (default 0.5). Species-level "
            "assignments always receive w_res = 1.0."
        ),
        "enterobacter_genus_weight": (
            "Optional override of w_res specifically for Enterobacter spp. "
            "classified at genus level (e.g. set to 1.0 if genus-level "
            "Enterobacter spp. should not be attenuated). Defaults to genus_weight."
        ),
        "min_confidence": (
            "Features whose numeric taxonomy Confidence is below this threshold "
            "are excluded from ESKAPE counts (Resolution = 'low-confidence'). "
            "Default 0.0 (no confidence filtering)."
        ),
        "include_ecoli": (
            "When True, extends the 6-group ESKAPE panel to ESKAPEE by adding "
            "Escherichia coli (and SILVA 'Escherichia-Shigella' at genus level). "
            "Default False (strict ESKAPE)."
        ),
        "include_species_complexes": (
            "When True (default), maps closely related members of official EUCAST "
            "species complexes that are indistinguishable on short 16S amplicons "
            "(Enterobacter cloacae complex, Klebsiella pneumoniae complex, "
            "Acinetobacter baumannii-pittii-nosocomialis group) to their "
            "corresponding ESKAPE species weight."
        ),
        "weight_basis": (
            "Basis for P_EUCAST intrinsic resistance weights: 'classes' (default; "
            "number of distinct primary antimicrobial classes in AMR::antimicrobials) "
            "or 'agents' (number of individual antimicrobial agents in "
            "AMR::intrinsic_resistant)."
        ),
    },
    output_descriptions={
        "indices": (
            "Per-sample ESKAPE Burden Index (EBI), normalized EBI (EBI / P_max), "
            "species vs. genus EBI components, unweighted ESKAPE relative abundance, "
            "richness, mean intrinsic weight, and per-sample QC metrics."
        ),
        "profile": (
            "Per-sample relative abundance, EBI contribution, and species-resolved "
            "fraction for each ESKAPE (or ESKAPEE) group."
        ),
        "mapping": (
            "Per-feature audit table recording parsed genus/species, assigned "
            "ESKAPE group, resolution category (species, genus, "
            "non-target-congener, low-confidence, unassigned, non-eskape), "
            "P_EUCAST, w_res, effective weight, and provenance notes."
        ),
    },
    citations=[
        citations["rice2008eskape"],
        citations["deoliveira2020eskape"],
        citations["leclercq2013eucast"],
        citations["eucast2023expected"],
        citations["berends2022amr"],
    ],
    name="Compute the ESKAPE Burden Index (EBI)",
    examples={
        "compute_ebi_basic": ex.compute_ebi_basic,
        "compute_ebi_eskapee": ex.compute_ebi_eskapee,
    },
    description=(
        "Computes the ESKAPE Burden Index (EBI = sum_i A_i * P_EUCAST,i * w_res,i) "
        "from a 16S rRNA feature table and taxonomy, outputting sample-level "
        "indices, per-taxon burden decomposition, and a complete per-ASV audit table."
    ),
)

plugin.methods.register_function(
    function=sensitivity,
    inputs={
        "table": FeatureTable[Frequency],
        "taxonomy": FeatureData[Taxonomy],
        "custom_weights": EucastWeights,
    },
    parameters={
        "min_confidence": Float % Range(0, 1, inclusive_end=True),
        "include_ecoli": Bool,
        "include_species_complexes": Bool,
        "weight_basis": Str % Choices(WEIGHT_BASES),
        "grid": Str,
    },
    outputs=[
        ("sensitivity_table", SampleData[EskapeSensitivity]),
    ],
    input_descriptions={
        "table": "Feature table of raw ASV/OTU counts.",
        "taxonomy": "Taxonomic classifications for features.",
        "custom_weights": "Optional custom EUCAST intrinsic resistance weight table.",
    },
    parameter_descriptions={
        "min_confidence": "Minimum taxonomy Confidence threshold (default 0.0).",
        "include_ecoli": "Include Escherichia coli (ESKAPEE mode). Default False.",
        "include_species_complexes": "Include EUCAST species complexes. Default True.",
        "weight_basis": "Basis for P_EUCAST weights: 'classes' (default) or 'agents'.",
        "grid": (
            "Comma-separated grid of genus attenuation factors w_res in [0, 1] "
            "(default '0.0,0.25,0.5,0.75,1.0')."
        ),
    },
    output_descriptions={
        "sensitivity_table": (
            "Per-sample EBI values across the w_res grid, together with EBI range, "
            "coefficient of variation, endpoint ranks, and maximum rank shift."
        ),
    },
    citations=[
        citations["eucast2023expected"],
        citations["berends2022amr"],
    ],
    name="Sensitivity analysis of EBI to genus attenuation (w_res)",
    examples={"sensitivity_basic": ex.sensitivity_basic},
    description=(
        "Evaluates the robustness of per-sample EBI values and relative sample "
        "rankings as the genus-level taxonomic attenuation factor w_res varies "
        "from species-only (0.0) to unattenuated genus inclusion (1.0)."
    ),
)

# Register Visualizer
plugin.visualizers.register_function(
    function=summarize,
    inputs={
        "indices": SampleData[EskapeIndices],
        "profile": SampleData[EskapeProfile],
        "mapping": FeatureData[EskapeMapping],
        "sensitivity_table": SampleData[EskapeSensitivity],
    },
    parameters={
        "metadata": Metadata,
        "group_column": Str,
        "subject_column": Str,
    },
    input_descriptions={
        "indices": "Calculated ESKAPE Burden Index table.",
        "profile": "Per-group ESKAPE abundance and EBI decomposition table.",
        "mapping": "Optional per-feature audit mapping table.",
        "sensitivity_table": "Optional sensitivity analysis table across w_res values.",
    },
    parameter_descriptions={
        "metadata": "Optional sample metadata.",
        "group_column": (
            "Categorical metadata column whose groups are compared statistically "
            "(Mann-Whitney U or Kruskal-Wallis with Benjamini-Hochberg FDR)."
        ),
        "subject_column": (
            "Metadata column identifying repeated sampling units (subjects or "
            "surfaces). Samples from the same unit within a group are averaged "
            "before group testing."
        ),
    },
    name="Summarize ESKAPE Burden Index (EBI) and taxonomic QC",
    examples={"summarize_by_zone": ex.summarize_by_zone},
    description=(
        "Generates an interactive offline HTML dashboard (.qzv) showing per-sample "
        "EBI decomposition across ESKAPE taxa, unweighted abundance vs. EBI "
        "weighting plots, taxonomic-resolution QC, sensitivity curves, applied "
        "EUCAST weights, and non-parametric group comparisons."
    ),
)

import q2_eskape._transformer  # noqa: E402,F401  (registers transformers)
