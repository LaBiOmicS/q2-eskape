"""Core algorithms for the ESKAPE Burden Index (EBI) in q2-eskape.

Mathematical formulation:

    EBI_sample = sum_{i in ESKAPE} ( A_i * P_EUCAST,i * w_res,i )

where:
    - A_i: relative abundance of ASV i in the total microbial community of
      the sample, normalized to [0, 1].
    - P_EUCAST,i: intrinsic resistance weight from EUCAST Expected Resistant
      Phenotypes v1.2 (extracted via the R AMR package), measured by default
      as the number of distinct primary antimicrobial classes (or individual
      antimicrobial agents when weight_basis='agents').
    - w_res,i: taxonomic resolution attenuation factor (1.0 for reliable
      species-level assignment; default 0.5 for conservative genus-level
      assignment).
"""
import os
import re
import warnings

import biom
import numpy as np
import pandas as pd

# Canonical ESKAPE (6 groups) and optional ESKAPEE (+ Escherichia coli)
ESKAPE_GROUPS = [
    "Enterococcus_faecium",
    "Staphylococcus_aureus",
    "Klebsiella_pneumoniae",
    "Acinetobacter_baumannii",
    "Pseudomonas_aeruginosa",
    "Enterobacter_spp",
]

ESKAPEE_GROUPS = ESKAPE_GROUPS + ["Escherichia_coli"]

GROUP_LABELS = {
    "Enterococcus_faecium": "Enterococcus faecium",
    "Staphylococcus_aureus": "Staphylococcus aureus",
    "Klebsiella_pneumoniae": "Klebsiella pneumoniae",
    "Acinetobacter_baumannii": "Acinetobacter baumannii",
    "Pseudomonas_aeruginosa": "Pseudomonas aeruginosa",
    "Enterobacter_spp": "Enterobacter spp.",
    "Escherichia_coli": "Escherichia coli",
}

LEVELS = ["species", "genus"]
WEIGHT_BASES = ["classes", "agents"]
QC_PREFIX = "qc_"

DATA_DIR = os.path.join(os.path.dirname(__file__), "data")
WEIGHTS_REFERENCE = os.path.join(DATA_DIR, "eucast_intrinsic_weights.tsv")
SYNONYMS_REFERENCE = os.path.join(DATA_DIR, "synonyms_and_complexes.tsv")

# Regexes for multi-database 16S taxonomy parsing (SILVA, Greengenes2, GTDB,
# Greengenes 13_8, RDP).
RANK_PREFIX_RE = re.compile(r"^(?:[dDkKpPcCoOfFgGsS]__|D_\d+__)")
# GTDB / Greengenes2 / SILVA alphabetical or numeric clade suffixes appended
# to genus names or epithets: e.g. Pseudomonas_E, Enterococcus_B, coli_D.
SUFFIX_TOKEN_RE = re.compile(r"(?:\d+|[A-Z]{1,2})")
SUBSP_TOKEN_RE = re.compile(r"^(?:subsp\.?|ssp\.?)$", re.IGNORECASE)

UNINFORMATIVE_PREFIXES = (
    "uncultured",
    "unidentified",
    "unclassified",
    "unknown",
    "unassigned",
    "ambiguous",
    "metagenome",
    "environmental",
    "incertae",
    "endosymbiont",
    "candidate",
    "bacterium",
)

SP_PLACEHOLDER_TOKENS = {"sp", "sp.", "spp", "spp.", "cf", "cf.", "aff", "aff."}


def load_weights_reference():
    """Loads the built-in EUCAST/AMR intrinsic resistance weight table."""
    df = pd.read_csv(WEIGHTS_REFERENCE, sep="\t", dtype=str)
    df["weight_classes"] = pd.to_numeric(df["weight_classes"], errors="raise")
    df["weight_agents"] = pd.to_numeric(df["weight_agents"], errors="raise")
    return df


def load_synonyms_reference():
    """Loads built-in species complexes, historical basionyms and genus aliases."""
    return pd.read_csv(SYNONYMS_REFERENCE, sep="\t", dtype=str)


def _is_uninformative(name):
    """True for placeholder taxonomic labels such as 'uncultured_bacterium'."""
    lower = name.strip().lower()
    return (
        not lower
        or lower.startswith(UNINFORMATIVE_PREFIXES)
        or "metagenome" in lower
        or "uncultured" in lower
        or lower in SP_PLACEHOLDER_TOKENS
    )


def _clean_tokens(raw):
    """Splits a rank string into cleaned tokens, stripping database clade
    suffixes (e.g. Pseudomonas_E -> Pseudomonas, coli_D -> coli) and square
    brackets around misclassified genera ([Enterobacter] -> Enterobacter)."""
    raw = re.sub(r"\[([A-Za-z-]+)\]", r"\1", raw.strip())
    tokens = [t for t in re.split(r"[\s_]+", raw) if t]
    kept = []
    for tok in tokens:
        if kept and SUFFIX_TOKEN_RE.fullmatch(tok):
            continue
        if kept and SUBSP_TOKEN_RE.fullmatch(tok):
            continue
        kept.append(tok)
    return kept


def _clean_genus_label(raw):
    """Normalizes a genus label while preserving SILVA composite hyphenated
    names such as 'Escherichia-Shigella'."""
    tokens = _clean_tokens(raw)
    if not tokens:
        return None
    genus = tokens[0]
    # Remove trailing GTDB/SILVA suffix attached after a hyphen? No: keep
    # 'Escherichia-Shigella' intact so synonym lookup catches it explicitly.
    return genus


def _is_species_placeholder_epithet(epithet):
    """True when the second token is a placeholder ('sp.', 'sp', 'uncultured',
    strain codes with digits) rather than a valid species epithet."""
    low = epithet.lower().strip(".")
    if low in {"sp", "spp", "cf", "aff", "bacterium", "group", "taxon"}:
        return True
    if any(low.startswith(p) for p in UNINFORMATIVE_PREFIXES):
        return True
    if any(ch.isdigit() for ch in epithet):
        return True
    return False


def _clean_species_label(raw, genus):
    """Normalizes a species field into a binomial (or '/'-separated binomials)
    or returns None if the field does not name a real species."""
    raw = raw.strip()
    if not raw or _is_uninformative(raw):
        return None

    # Handle multi-species slash labels such as
    # "Klebsiella_pneumoniae/variicola" or "Staphylococcus aureus/epidermidis"
    if "/" in raw:
        parts = [p.strip() for p in raw.split("/") if p.strip()]
        expanded = []
        base_genus = genus
        for idx, part in enumerate(parts):
            toks = _clean_tokens(part)
            if not toks:
                continue
            if idx == 0 and len(toks) >= 2 and toks[0][:1].isupper():
                base_genus = toks[0]
                epithet = toks[1]
                if not _is_species_placeholder_epithet(epithet):
                    expanded.append(f"{base_genus} {epithet}")
            elif len(toks) >= 2 and toks[0][:1].isupper():
                epithet = toks[1]
                if not _is_species_placeholder_epithet(epithet):
                    expanded.append(f"{toks[0]} {epithet}")
            elif base_genus:
                epithet = toks[0]
                if not _is_species_placeholder_epithet(epithet):
                    expanded.append(f"{base_genus} {epithet}")
        return "/".join(expanded) if expanded else None

    tokens = _clean_tokens(raw)
    if not tokens:
        return None

    # Check whether the species field already contains a capitalized genus
    if tokens[0][:1].isupper():
        if len(tokens) < 2:
            return None
        sp_genus = tokens[0]
        epithet = tokens[1]
        if _is_species_placeholder_epithet(epithet):
            return None
        # Preserve "complex" marker if present (e.g. "Enterobacter cloacae complex")
        if len(tokens) >= 3 and tokens[2].lower() == "complex":
            return f"{sp_genus} {epithet} complex"
        return f"{sp_genus} {epithet}"

    # Epithet only (e.g. Greengenes 13_8: g__Pseudomonas; s__aeruginosa)
    if genus:
        epithet = tokens[0]
        if _is_species_placeholder_epithet(epithet):
            return None
        if len(tokens) >= 2 and tokens[1].lower() == "complex":
            return f"{genus} {epithet} complex"
        return f"{genus} {epithet}"

    return None


def parse_taxonomy_string(tax_str):
    """Parses QIIME 2 taxonomy strings from SILVA, Greengenes2, GTDB,
    Greengenes 13_8, or RDP into ``(genus, species)``.

    Database clade suffixes (``Pseudomonas_E``, ``Enterococcus_B``,
    ``coli_D``) are removed, uninformative placeholders (``uncultured``,
    ``metagenome``, ``sp.``) are ignored, and multi-species labels are
    returned as ``'/'``-separated binomials.
    """
    if not isinstance(tax_str, str) or not tax_str.strip():
        return None, None

    ranks = [r.strip() for r in tax_str.split(";")]
    has_prefixes = any(RANK_PREFIX_RE.match(r) for r in ranks)
    genus_raw = None
    species_raw = None

    for pos, rank in enumerate(ranks):
        clean_r = RANK_PREFIX_RE.sub("", rank).strip()
        if not clean_r or _is_uninformative(clean_r):
            continue
        if has_prefixes:
            low_rank = rank.lower()
            if low_rank.startswith(("g__", "d_5__")):
                genus_raw = clean_r
            elif low_rank.startswith(("s__", "d_6__")):
                species_raw = clean_r
        else:
            if pos == 5:
                genus_raw = clean_r
            elif pos == 6:
                species_raw = clean_r

    genus = _clean_genus_label(genus_raw) if genus_raw else None
    species = _clean_species_label(species_raw, genus) if species_raw else None

    # If genus was missing/uninformative but species carried a binomial,
    # recover the genus from the binomial.
    if genus is None and species:
        first_sp = species.split("/")[0]
        genus = first_sp.split(" ")[0]

    return genus, species


def species_candidates(species):
    """Splits a multi-species label into individual binomial candidates."""
    if not species:
        return []
    return [c.strip() for c in species.split("/") if c.strip()]


def build_weight_tables(
    include_ecoli=False,
    include_species_complexes=True,
    weight_basis="classes",
    custom_weights=None,
):
    """Builds species-level and genus-level lookup dictionaries for the active
    ESKAPE/ESKAPEE panel.

    Returns
    -------
    active_groups : list[str]
        Ordered canonical ESKAPE/ESKAPEE group names.
    species_lookup : dict[str, dict]
        Lowercase species name -> {eskape_group, taxon, weight, note}.
    genus_lookup : dict[str, dict]
        Lowercase genus name -> {eskape_group, taxon, weight, note}.
    p_max : float
        Maximum single-taxon P_EUCAST weight across the active panel (used to
        compute EBI_normalized = EBI / p_max).
    """
    if weight_basis not in WEIGHT_BASES:
        raise ValueError(
            "Invalid weight_basis %r. Expected one of: %s."
            % (weight_basis, ", ".join(WEIGHT_BASES))
        )

    active_groups = list(ESKAPEE_GROUPS if include_ecoli else ESKAPE_GROUPS)
    active_panels = {"ESKAPE", "ESKAPEE"} if include_ecoli else {"ESKAPE"}

    ref_df = load_weights_reference()
    ref_df = ref_df[ref_df["panel"].isin(active_panels)].copy()
    weight_col = "weight_classes" if weight_basis == "classes" else "weight_agents"

    species_lookup = {}
    genus_lookup = {}

    # Seed canonical species and genus rules from EUCAST/AMR table
    canonical_species_meta = {}
    for _, row in ref_df.iterrows():
        grp = row["eskape_group"]
        taxon = row["taxon"].strip()
        level = row["level"].strip().lower()
        weight = float(row[weight_col])
        note = str(row["eucast_rule_source"])
        entry = {
            "eskape_group": grp,
            "taxon": taxon,
            "weight": weight,
            "note": note,
        }
        if level == "species":
            species_lookup[taxon.lower()] = entry
            canonical_species_meta[taxon.lower()] = entry
        elif level == "genus":
            genus_lookup[taxon.lower()] = entry

    # Add synonyms and EUCAST species complexes
    syn_df = load_synonyms_reference()
    for _, row in syn_df.iterrows():
        grp = row["eskape_group"].strip()
        if grp not in active_groups:
            continue
        category = row["category"].strip().lower()
        alias = row["alias"].strip()
        canonical = row["canonical_taxon"].strip()
        syn_note = row["note"].strip()

        if category == "genus_synonym":
            base = genus_lookup.get(canonical.lower())
            if base is not None:
                genus_lookup[alias.lower()] = {
                    "eskape_group": grp,
                    "taxon": base["taxon"],
                    "weight": base["weight"],
                    "note": syn_note,
                }
        elif category in {"target_species", "synonym"} or (
            category == "species_complex" and include_species_complexes
        ):
            base = canonical_species_meta.get(canonical.lower())
            if base is not None:
                species_lookup[alias.lower()] = {
                    "eskape_group": grp,
                    "taxon": base["taxon"],
                    "weight": base["weight"],
                    "note": syn_note,
                }

    # Apply user-supplied overrides / additions if provided
    if custom_weights is not None:
        cw = custom_weights.copy()
        cw.columns = [c.strip() for c in cw.columns]
        for _, row in cw.iterrows():
            grp = str(row["eskape_group"]).strip()
            taxon = str(row["taxon"]).strip()
            level = str(row["level"]).strip().lower()
            weight = float(row["weight"])
            note = (
                str(row["note"]).strip()
                if "note" in cw.columns and pd.notna(row["note"])
                else "User-supplied custom weight"
            )
            if grp not in active_groups:
                active_groups.append(grp)
            entry = {
                "eskape_group": grp,
                "taxon": taxon,
                "weight": weight,
                "note": note,
            }
            if level == "species":
                species_lookup[taxon.lower()] = entry
            elif level == "genus":
                genus_lookup[taxon.lower()] = entry

    all_weights = [
        e["weight"] for e in list(species_lookup.values()) + list(genus_lookup.values())
    ]
    p_max = max(all_weights) if all_weights else 1.0
    if p_max <= 0:
        p_max = 1.0

    return active_groups, species_lookup, genus_lookup, p_max


def classify_feature(
    tax_str,
    confidence,
    min_confidence,
    species_lookup,
    genus_lookup,
    genus_weight=0.5,
    enterobacter_genus_weight=None,
):
    """Classifies one feature's taxonomy into an ESKAPE group and computes its
    EUCAST intrinsic resistance weight and resolution attenuation factor.

    Returns a dictionary with keys:
        Parsed_Genus, Parsed_Species, ESKAPE_Group, Resolution,
        Matched_Reference_Taxon, P_EUCAST, w_res, Effective_Weight, Notes.
    """
    base = {
        "Parsed_Genus": "",
        "Parsed_Species": "",
        "ESKAPE_Group": "Non-ESKAPE",
        "Resolution": "non-eskape",
        "Matched_Reference_Taxon": "",
        "P_EUCAST": 0.0,
        "w_res": 0.0,
        "Effective_Weight": 0.0,
        "Notes": "",
    }

    if confidence is not None and pd.notna(confidence):
        if float(confidence) < float(min_confidence):
            base["Resolution"] = "low-confidence"
            base["Notes"] = (
                f"Confidence {float(confidence):.3f} < min_confidence {float(min_confidence):.3f}"
            )
            return base

    genus, species = parse_taxonomy_string(tax_str)
    base["Parsed_Genus"] = genus or ""
    base["Parsed_Species"] = species or ""

    if not genus and not species:
        base["Resolution"] = "unassigned"
        base["Notes"] = "No genus or species rank parsed"
        return base

    # Determine genus-level lookup entry (handles SILVA 'Escherichia-Shigella')
    genus_entry = genus_lookup.get(genus.lower()) if genus else None

    def _w_genus_for(grp):
        if grp == "Enterobacter_spp" and enterobacter_genus_weight is not None:
            return float(enterobacter_genus_weight)
        return float(genus_weight)

    # 1. Species-level matching (including multi-species slash labels)
    candidates = species_candidates(species)
    if candidates:
        hits = [species_lookup.get(c.lower()) for c in candidates]
        non_null_hits = [h for h in hits if h is not None]

        if len(non_null_hits) == len(candidates):
            # All candidates are target species; check they agree on group
            groups_hit = {h["eskape_group"] for h in non_null_hits}
            if len(groups_hit) == 1:
                chosen = min(non_null_hits, key=lambda h: h["weight"])
                note = chosen["note"]
                if len(candidates) > 1:
                    note = f"Concordant multi-species match; {note}"
                base.update(
                    {
                        "ESKAPE_Group": chosen["eskape_group"],
                        "Resolution": "species",
                        "Matched_Reference_Taxon": chosen["taxon"],
                        "P_EUCAST": chosen["weight"],
                        "w_res": 1.0,
                        "Effective_Weight": chosen["weight"],
                        "Notes": note,
                    }
                )
                return base

        if len(non_null_hits) > 0 and len(non_null_hits) < len(candidates):
            # Mixed target + non-target multi-species label (e.g. S. aureus/epidermidis):
            # cannot assert species; conservatively attenuate to genus level if possible.
            if genus_entry is not None:
                w_res = _w_genus_for(genus_entry["eskape_group"])
                p_val = genus_entry["weight"]
                base.update(
                    {
                        "ESKAPE_Group": genus_entry["eskape_group"],
                        "Resolution": "genus",
                        "Matched_Reference_Taxon": genus_entry["taxon"],
                        "P_EUCAST": p_val,
                        "w_res": w_res,
                        "Effective_Weight": p_val * w_res,
                        "Notes": (
                            "Ambiguous multi-species label; attenuated to "
                            f"genus consensus ({genus_entry['note']})"
                        ),
                    }
                )
                return base

        # Named species did not match a target species.
        # Special case: Enterobacter spp. encompasses the whole genus; a named
        # non-cloacae Enterobacter species (e.g. Enterobacter soli) belongs to
        # Enterobacter_spp with the conservative genus-level weight.
        if genus_entry is not None and genus_entry["eskape_group"] == "Enterobacter_spp":
            w_res = _w_genus_for("Enterobacter_spp")
            p_val = genus_entry["weight"]
            base.update(
                {
                    "ESKAPE_Group": "Enterobacter_spp",
                    "Resolution": "genus",
                    "Matched_Reference_Taxon": genus_entry["taxon"],
                    "P_EUCAST": p_val,
                    "w_res": w_res,
                    "Effective_Weight": p_val * w_res,
                    "Notes": (
                        "Non-cloacae Enterobacter species; assigned conservative "
                        f"Enterobacter genus weight ({genus_entry['note']})"
                    ),
                }
            )
            return base

        # Named non-target species in an ESKAPE genus (e.g. S. epidermidis,
        # E. faecalis, P. putida, K. oxytoca, A. lwoffii) -> excluded.
        if genus_entry is not None:
            base["Resolution"] = "non-target-congener"
            base["Notes"] = (
                f"Named non-target species in ESKAPE genus {genus_entry['taxon']}"
            )
            return base

        return base

    # 2. Genus-only classification (species unresolved or placeholder)
    if genus_entry is not None:
        w_res = _w_genus_for(genus_entry["eskape_group"])
        p_val = genus_entry["weight"]
        base.update(
            {
                "ESKAPE_Group": genus_entry["eskape_group"],
                "Resolution": "genus",
                "Matched_Reference_Taxon": genus_entry["taxon"],
                "P_EUCAST": p_val,
                "w_res": w_res,
                "Effective_Weight": p_val * w_res,
                "Notes": genus_entry["note"],
            }
        )
        return base

    return base


def _taxon_series(taxonomy):
    if isinstance(taxonomy, pd.Series):
        return taxonomy
    if "Taxon" in taxonomy.columns:
        return taxonomy["Taxon"]
    return taxonomy.iloc[:, 0]


def _confidence_series(taxonomy):
    if isinstance(taxonomy, pd.DataFrame) and "Confidence" in taxonomy.columns:
        return pd.to_numeric(taxonomy["Confidence"], errors="coerce")
    return None


def index_columns(indices):
    """Returns non-QC numeric metric column names of an EskapeIndices table."""
    return [c for c in indices.columns if not c.startswith(QC_PREFIX)]


def _map_features(
    feature_ids,
    taxonomy,
    species_lookup,
    genus_lookup,
    min_confidence,
    genus_weight,
    enterobacter_genus_weight,
):
    taxa = _taxon_series(taxonomy)
    confidences = _confidence_series(taxonomy)

    missing = [fid for fid in feature_ids if fid not in taxa.index]
    if missing:
        warnings.warn(
            "%d feature(s) in the feature table were not found in taxonomy "
            "(e.g. %r) and will be treated as unassigned."
            % (len(missing), missing[0]),
            UserWarning,
        )

    rows = []
    for fid in feature_ids:
        tax_str = taxa.get(fid, "")
        conf = confidences.get(fid, np.nan) if confidences is not None else np.nan
        rec = classify_feature(
            tax_str=tax_str,
            confidence=conf,
            min_confidence=min_confidence,
            species_lookup=species_lookup,
            genus_lookup=genus_lookup,
            genus_weight=genus_weight,
            enterobacter_genus_weight=enterobacter_genus_weight,
        )
        rec["Feature ID"] = fid
        rec["Taxon"] = str(tax_str) if pd.notna(tax_str) else ""
        rec["Confidence"] = float(conf) if pd.notna(conf) else np.nan
        rows.append(rec)

    cols = [
        "Feature ID",
        "Taxon",
        "Confidence",
        "Parsed_Genus",
        "Parsed_Species",
        "ESKAPE_Group",
        "Resolution",
        "Matched_Reference_Taxon",
        "P_EUCAST",
        "w_res",
        "Effective_Weight",
        "Notes",
    ]
    mapping_df = pd.DataFrame(rows, columns=cols).set_index("Feature ID")
    return mapping_df


def compute_ebi(
    table: biom.Table,
    taxonomy: pd.DataFrame,
    custom_weights: pd.DataFrame = None,
    genus_weight: float = 0.5,
    enterobacter_genus_weight: float = None,
    min_confidence: float = 0.0,
    include_ecoli: bool = False,
    include_species_complexes: bool = True,
    weight_basis: str = "classes",
) -> (pd.DataFrame, pd.DataFrame, pd.DataFrame):
    """Computes the ESKAPE Burden Index (EBI), per-taxon ESKAPE profile, and
    per-feature taxonomic/pharmacological audit mapping from 16S rRNA data."""
    if table.is_empty():
        raise ValueError("Feature table is empty.")

    sample_ids = list(table.ids(axis="sample"))
    feature_ids = list(table.ids(axis="observation"))

    active_groups, species_lookup, genus_lookup, p_max = build_weight_tables(
        include_ecoli=include_ecoli,
        include_species_complexes=include_species_complexes,
        weight_basis=weight_basis,
        custom_weights=custom_weights,
    )

    mapping_df = _map_features(
        feature_ids=feature_ids,
        taxonomy=taxonomy,
        species_lookup=species_lookup,
        genus_lookup=genus_lookup,
        min_confidence=min_confidence,
        genus_weight=genus_weight,
        enterobacter_genus_weight=enterobacter_genus_weight,
    )

    # Sparse matrix: (n_features x n_samples)
    mat = table.matrix_data.tocsc()
    if (mat.data < 0).any():
        raise ValueError("Feature table contains negative counts.")

    depths = np.asarray(mat.sum(axis=0)).ravel().astype(float)
    empty_samples = depths == 0
    if empty_samples.any():
        warnings.warn(
            "%d sample(s) have zero total reads; EBI indices will be NaN for "
            "those samples." % int(empty_samples.sum()),
            UserWarning,
        )

    safe_depths = np.where(empty_samples, 1.0, depths)
    # Relative abundances: features x samples
    inv_depths = 1.0 / safe_depths

    res_arr = mapping_df["Resolution"].to_numpy()
    grp_arr = mapping_df["ESKAPE_Group"].to_numpy()
    eff_w = mapping_df["Effective_Weight"].to_numpy(dtype=float)

    is_species = res_arr == "species"
    is_genus = res_arr == "genus"
    is_eskape = is_species | is_genus
    is_low_conf = res_arr == "low-confidence"
    is_congener = res_arr == "non-target-congener"

    def _weighted_sample_sum(weights_1d):
        return np.asarray(weights_1d @ mat).ravel().astype(float)

    eskape_reads = _weighted_sample_sum(is_eskape.astype(float))
    species_reads = _weighted_sample_sum(is_species.astype(float))
    genus_reads = _weighted_sample_sum(is_genus.astype(float))
    low_conf_reads = _weighted_sample_sum(is_low_conf.astype(float))
    congener_reads = _weighted_sample_sum(is_congener.astype(float))

    ebi_total = _weighted_sample_sum(eff_w) * inv_depths
    ebi_species = _weighted_sample_sum(np.where(is_species, eff_w, 0.0)) * inv_depths
    ebi_genus = _weighted_sample_sum(np.where(is_genus, eff_w, 0.0)) * inv_depths
    ebi_normalized = ebi_total / p_max

    eskape_abund = eskape_reads * inv_depths
    eskape_sp_abund = species_reads * inv_depths
    eskape_gen_abund = genus_reads * inv_depths

    # Count detected ESKAPE ASVs per sample
    eskape_mat = mat[is_eskape, :]
    eskape_asv_count = np.asarray((eskape_mat > 0).sum(axis=0)).ravel().astype(float)

    # Per-group profile (abundance, EBI contribution, species fraction)
    profile_cols = {}
    group_present_matrix = np.zeros((len(active_groups), len(sample_ids)), dtype=float)
    for g_idx, grp in enumerate(active_groups):
        in_grp = grp_arr == grp
        in_grp_sp = in_grp & is_species

        grp_reads = _weighted_sample_sum(in_grp.astype(float))
        grp_sp_reads = _weighted_sample_sum(in_grp_sp.astype(float))
        grp_abund = grp_reads * inv_depths
        grp_ebi = _weighted_sample_sum(np.where(in_grp, eff_w, 0.0)) * inv_depths

        with np.errstate(divide="ignore", invalid="ignore"):
            grp_sp_frac = np.where(grp_reads > 0, grp_sp_reads / grp_reads, np.nan)

        grp_abund = np.where(empty_samples, np.nan, grp_abund)
        grp_ebi = np.where(empty_samples, np.nan, grp_ebi)
        grp_sp_frac = np.where(empty_samples, np.nan, grp_sp_frac)

        profile_cols[f"{grp}_abundance"] = grp_abund
        profile_cols[f"{grp}_ebi"] = grp_ebi
        profile_cols[f"{grp}_species_frac"] = grp_sp_frac
        group_present_matrix[g_idx, :] = (grp_reads > 0).astype(float)

    eskape_richness = group_present_matrix.sum(axis=0)

    with np.errstate(divide="ignore", invalid="ignore"):
        mean_weight = np.where(eskape_abund > 0, ebi_total / eskape_abund, np.nan)
        qc_sp_frac = np.where(eskape_reads > 0, species_reads / eskape_reads, np.nan)

    qc_low_conf_frac = low_conf_reads * inv_depths
    qc_congener_frac = congener_reads * inv_depths

    # Mask zero-depth samples to NaN for ratio/index columns
    for arr in (
        ebi_total,
        ebi_normalized,
        ebi_species,
        ebi_genus,
        eskape_abund,
        eskape_sp_abund,
        eskape_gen_abund,
        mean_weight,
        qc_sp_frac,
        qc_low_conf_frac,
        qc_congener_frac,
    ):
        arr[empty_samples] = np.nan

    indices_df = pd.DataFrame(
        {
            "EBI": ebi_total,
            "EBI_normalized": ebi_normalized,
            "EBI_species": ebi_species,
            "EBI_genus": ebi_genus,
            "eskape_abundance": eskape_abund,
            "eskape_species_abundance": eskape_sp_abund,
            "eskape_genus_abundance": eskape_gen_abund,
            "eskape_richness": eskape_richness,
            "eskape_asv_count": eskape_asv_count,
            "mean_intrinsic_weight": mean_weight,
            "qc_depth": depths,
            "qc_eskape_reads": eskape_reads,
            "qc_eskape_species_fraction": qc_sp_frac,
            "qc_low_confidence_fraction": qc_low_conf_frac,
            "qc_congener_fraction": qc_congener_frac,
        },
        index=pd.Index(sample_ids, name="sample-id"),
    )

    profile_df = pd.DataFrame(
        profile_cols,
        index=pd.Index(sample_ids, name="sample-id"),
    )

    return indices_df, profile_df, mapping_df


def _parse_sensitivity_grid(grid_str):
    """Parses a comma-separated string of genus attenuation weights in [0, 1]."""
    if not isinstance(grid_str, str) or not grid_str.strip():
        raise ValueError("grid must be a non-empty comma-separated list of floats in [0, 1].")
    values = []
    for raw in grid_str.split(","):
        tok = raw.strip()
        if not tok:
            continue
        try:
            val = float(tok)
        except ValueError:
            raise ValueError("Invalid numeric value %r in grid." % tok)
        if not (0.0 <= val <= 1.0):
            raise ValueError(
                "All grid values must lie in [0, 1]; got %r." % val
            )
        values.append(val)
    values = sorted(set(values))
    if len(values) < 2:
        raise ValueError("grid must contain at least two distinct values in [0, 1].")
    return values


def sensitivity(
    table: biom.Table,
    taxonomy: pd.DataFrame,
    custom_weights: pd.DataFrame = None,
    min_confidence: float = 0.0,
    include_ecoli: bool = False,
    include_species_complexes: bool = True,
    weight_basis: str = "classes",
    grid: str = "0.0,0.25,0.5,0.75,1.0",
) -> pd.DataFrame:
    """Evaluates the sensitivity of EBI scores and sample rankings to the
    genus-level taxonomic attenuation factor ``w_res`` across a grid of
    candidate values."""
    grid_vals = _parse_sensitivity_grid(grid)
    cols = {}
    ebi_matrix = []
    col_names = []

    for w_val in grid_vals:
        col = f"EBI_w{w_val:.2f}"
        idx_df, _, _ = compute_ebi(
            table=table,
            taxonomy=taxonomy,
            custom_weights=custom_weights,
            genus_weight=w_val,
            enterobacter_genus_weight=None,
            min_confidence=min_confidence,
            include_ecoli=include_ecoli,
            include_species_complexes=include_species_complexes,
            weight_basis=weight_basis,
        )
        cols[col] = idx_df["EBI"]
        ebi_matrix.append(idx_df["EBI"].to_numpy(dtype=float))
        col_names.append(col)

    sens_df = pd.DataFrame(cols)
    sens_df.index.name = "sample-id"

    arr = np.vstack(ebi_matrix)  # (n_grid x n_samples)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ebi_min = np.nanmin(arr, axis=0)
        ebi_max = np.nanmax(arr, axis=0)
        ebi_mean = np.nanmean(arr, axis=0)
        ebi_std = np.nanstd(arr, axis=0)

    sens_df["EBI_range"] = ebi_max - ebi_min
    with np.errstate(divide="ignore", invalid="ignore"):
        sens_df["EBI_cv"] = np.where(ebi_mean > 0, ebi_std / ebi_mean, np.nan)

    # Compute per-grid sample ranks (1 = highest EBI) and maximum rank shift
    ranks = []
    for col in col_names:
        r = sens_df[col].rank(ascending=False, method="average")
        ranks.append(r.to_numpy(dtype=float))
    rank_arr = np.vstack(ranks)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sens_df["rank_first"] = rank_arr[0]
        sens_df["rank_last"] = rank_arr[-1]
        sens_df["max_rank_shift"] = np.nanmax(rank_arr, axis=0) - np.nanmin(rank_arr, axis=0)

    return sens_df
