import json
import os
import re
import shutil
import warnings

import jinja2
import numpy as np
import pandas as pd
import qiime2
from scipy.stats import kruskal, mannwhitneyu, spearmanr

from ._methods import GROUP_LABELS, QC_PREFIX, index_columns

ASSET_DIR = os.path.join(os.path.dirname(__file__), "assets", "web")

# Colorblind-safe Okabe-Ito / Tol palette for ESKAPE (+ E. coli) groups
COLOR_MAP = {
    "Enterococcus faecium": "#E69F00",
    "Staphylococcus aureus": "#56B4E9",
    "Klebsiella pneumoniae": "#009E73",
    "Acinetobacter baumannii": "#D55E00",
    "Pseudomonas aeruginosa": "#CC79A7",
    "Enterobacter spp.": "#0072B2",
    "Escherichia coli": "#999999",
}

FDR_ALPHA = 0.05
PRIMARY_PLOT_METRICS = [
    "EBI",
    "EBI_normalized",
    "eskape_abundance",
    "mean_intrinsic_weight",
]


def _json_for_script(obj):
    """Serializes obj to JSON safe to embed inside a <script> tag."""
    return json.dumps(obj).replace("</", "<\\/")


def _finite_or_none(value):
    try:
        val = float(value)
    except (TypeError, ValueError):
        return None
    return val if np.isfinite(val) else None


def benjamini_hochberg(pvals):
    """Benjamini-Hochberg FDR-adjusted q-values (same order as input)."""
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    if n == 0:
        return pvals
    order = np.argsort(pvals)
    ranked = pvals[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    qvals = np.empty(n)
    qvals[order] = np.minimum(ranked, 1.0)
    return qvals


def analysis_units(indices, metadata, group_column, subject_column=None):
    """Joins indices to categorical group labels, optionally averaging repeated
    samples per subject within each group."""
    columns = metadata.columns
    if group_column not in columns:
        raise ValueError("Metadata column %r not found." % group_column)
    if columns[group_column].type != "categorical":
        raise ValueError("group_column %r must be categorical." % group_column)
    if subject_column is not None and subject_column not in columns:
        raise ValueError("Metadata column %r not found." % subject_column)

    meta_df = metadata.to_dataframe()
    keep = [group_column] + ([subject_column] if subject_column else [])
    design = meta_df[keep].dropna()
    design.columns = ["__group__"] + (["__subject__"] if subject_column else [])

    metrics = index_columns(indices)
    merged = indices[metrics].join(design, how="inner")
    if subject_column:
        merged["__subject__"] = merged["__subject__"].astype(str)
        merged = (
            merged.groupby(["__group__", "__subject__"])[metrics]
            .mean()
            .reset_index()
        )
    return merged, metrics


def group_comparisons(units, metrics):
    """Mann-Whitney U (two groups, AUC) or Kruskal-Wallis (>2 groups,
    epsilon-squared) across metrics with Benjamini-Hochberg FDR q-values."""
    results = []
    group_names = sorted(units["__group__"].astype(str).unique())
    for metric in metrics:
        data = {
            g: units.loc[units["__group__"].astype(str) == g, metric]
            .dropna()
            .to_numpy(dtype=float)
            for g in group_names
        }
        data = {g: v for g, v in data.items() if len(v) >= 2}
        if len(data) < 2:
            continue
        names = list(data)
        values = [data[g] for g in names]
        try:
            if len(values) == 2:
                stat, pval = mannwhitneyu(values[1], values[0], alternative="two-sided")
                method = "Mann-Whitney U"
                effect_name = "AUC (%s > %s)" % (names[1], names[0])
                effect = stat / (len(values[0]) * len(values[1]))
            else:
                stat, pval = kruskal(*values)
                method = "Kruskal-Wallis"
                n_total = sum(len(v) for v in values)
                effect_name = "epsilon-squared"
                effect = stat / (n_total - 1)
        except ValueError as e:
            warnings.warn("Skipping test of '%s': %s" % (metric, e), UserWarning)
            continue
        if np.isnan(pval):
            warnings.warn(
                "Skipping test of '%s': p-value is NaN (all values identical)." % metric,
                UserWarning,
            )
            continue
        results.append(
            {
                "metric": metric,
                "method": method,
                "groups": ", ".join(
                    "%s (n=%d, median=%.3g)" % (g, len(data[g]), np.median(data[g]))
                    for g in names
                ),
                "statistic": float(stat),
                "effect_name": effect_name,
                "effect": float(effect),
                "p_value": float(pval),
            }
        )

    qvals = benjamini_hochberg([r["p_value"] for r in results])
    for result, q in zip(results, qvals):
        result["q_value"] = float(q)
        result["significant"] = bool(q < FDR_ALPHA)
    return results


def _qc_summary(indices):
    labels = {
        QC_PREFIX + "depth": "Sequencing depth (reads/sample)",
        QC_PREFIX + "eskape_reads": "ESKAPE reads per sample",
        QC_PREFIX + "eskape_species_fraction": "Species-resolved fraction of ESKAPE reads",
        QC_PREFIX + "low_confidence_fraction": "Low-confidence filtered read fraction",
        QC_PREFIX + "congener_fraction": "Non-target congener read fraction",
    }
    rows = []
    for col, label in labels.items():
        if col not in indices.columns:
            continue
        values = pd.to_numeric(indices[col], errors="coerce").dropna()
        if values.empty:
            continue
        rows.append(
            {
                "label": label,
                "min": float(values.min()),
                "median": float(values.median()),
                "max": float(values.max()),
            }
        )
    return rows


def _extract_groups_from_profile(profile):
    groups = []
    for col in profile.columns:
        if col.endswith("_ebi"):
            groups.append(col[:-4])
    return groups


def _sensitivity_summary(sensitivity_table, group_lookup):
    """Builds long-format Vega-Lite records and pairwise Spearman rank
    stability metrics from an EskapeSensitivity table."""
    grid_cols = []
    for col in sensitivity_table.columns:
        m = re.fullmatch(r"EBI_w([0-9.]+)", col)
        if m:
            grid_cols.append((float(m.group(1)), col))
    grid_cols.sort(key=lambda x: x[0])

    long_rows = []
    for sample_id, row in sensitivity_table.iterrows():
        sid = str(sample_id)
        mg = group_lookup.get(sid, "All samples")
        for w_val, col in grid_cols:
            val = _finite_or_none(row[col])
            if val is not None:
                long_rows.append(
                    {
                        "sample_id": sid,
                        "meta_group": mg,
                        "w_genus": w_val,
                        "EBI": val,
                    }
                )

    corrs = []
    if len(grid_cols) >= 2:
        # Compare middle (or 0.5 if present) against endpoints, plus first vs last
        mid_idx = len(grid_cols) // 2
        for i, (w_val, _) in enumerate(grid_cols):
            if abs(w_val - 0.5) < 1e-6:
                mid_idx = i
                break
        pairs = []
        if mid_idx != 0:
            pairs.append((grid_cols[mid_idx], grid_cols[0]))
        if mid_idx != len(grid_cols) - 1:
            pairs.append((grid_cols[mid_idx], grid_cols[-1]))
        if len(grid_cols) >= 2 and (grid_cols[0], grid_cols[-1]) not in pairs:
            pairs.append((grid_cols[0], grid_cols[-1]))

        for (w1, c1), (w2, c2) in pairs:
            sub = sensitivity_table[[c1, c2]].dropna()
            if len(sub) < 3:
                continue
            r1 = sub[c1].rank(ascending=False, method="average")
            r2 = sub[c2].rank(ascending=False, method="average")
            shifts = (r1 - r2).abs()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                rho, pval = spearmanr(sub[c1], sub[c2])
            if np.isfinite(rho):
                corrs.append(
                    {
                        "pair": f"w={w1:.2f} vs w={w2:.2f}",
                        "rho": float(rho),
                        "pval": float(pval) if np.isfinite(pval) else 1.0,
                        "median_shift": float(shifts.median()),
                        "max_shift": float(shifts.max()),
                    }
                )

    return long_rows, corrs


def _active_weights_summary(mapping):
    if mapping is None or mapping.empty:
        return []
    sub = mapping[mapping["Resolution"].isin(["species", "genus"])].copy()
    if sub.empty:
        return []
    grouped = (
        sub.groupby(
            ["ESKAPE_Group", "Resolution", "Matched_Reference_Taxon", "P_EUCAST", "w_res",
             "Effective_Weight"],
            dropna=False,
        )
        .size()
        .reset_index(name="asv_count")
        .sort_values(["Effective_Weight", "ESKAPE_Group"], ascending=[False, True])
    )
    rows = []
    for _, r in grouped.iterrows():
        grp = str(r["ESKAPE_Group"])
        rows.append(
            {
                "group_label": GROUP_LABELS.get(grp, grp.replace("_", " ")),
                "resolution": str(r["Resolution"]),
                "taxon": str(r["Matched_Reference_Taxon"]),
                "p_eucast": float(r["P_EUCAST"]),
                "w_res": float(r["w_res"]),
                "eff_weight": float(r["Effective_Weight"]),
                "asv_count": int(r["asv_count"]),
            }
        )
    return rows


def summarize(
    output_dir: str,
    indices: pd.DataFrame,
    profile: pd.DataFrame,
    mapping: pd.DataFrame = None,
    sensitivity_table: pd.DataFrame = None,
    metadata: qiime2.Metadata = None,
    group_column: str = None,
    subject_column: str = None,
) -> None:
    if (group_column or subject_column) and metadata is None:
        raise ValueError("group_column and subject_column require metadata.")
    if subject_column and not group_column:
        raise ValueError("subject_column requires group_column.")

    data_dir = os.path.join(output_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    indices.to_csv(os.path.join(data_dir, "ebi_indices.tsv"), sep="\t", index_label="sample-id")
    profile.to_csv(os.path.join(data_dir, "eskape_profile.tsv"), sep="\t", index_label="sample-id")
    if mapping is not None:
        mapping.to_csv(
            os.path.join(data_dir, "eskape_mapping.tsv"), sep="\t", index_label="Feature ID"
        )
    if sensitivity_table is not None:
        sensitivity_table.to_csv(
            os.path.join(data_dir, "ebi_sensitivity.tsv"), sep="\t", index_label="sample-id"
        )

    # Copy vendored offline CSS and JS assets (Vega-Lite)
    for sub in ("css", "js"):
        shutil.copytree(
            os.path.join(ASSET_DIR, sub),
            os.path.join(output_dir, sub),
            dirs_exist_ok=True,
        )

    group_lookup = {}
    stats_results = []
    unit_label = "samples"
    if group_column:
        units, metrics = analysis_units(indices, metadata, group_column, subject_column)
        stats_results = group_comparisons(units, metrics)
        if subject_column:
            unit_label = f"subjects ({subject_column}, mean across samples per group)"
        meta_df = metadata.to_dataframe()
        for sid, val in meta_df[group_column].dropna().items():
            group_lookup[str(sid)] = str(val)

    # Stacked EBI decomposition records
    profile_groups = _extract_groups_from_profile(profile)
    decomp_records = []
    color_map_active = {}
    for grp in profile_groups:
        label = GROUP_LABELS.get(grp, grp.replace("_", " "))
        color_map_active[label] = COLOR_MAP.get(label, "#6c757d")

    for sid in profile.index:
        sid_str = str(sid)
        mg = group_lookup.get(sid_str, "All samples")
        total_ebi = (
            _finite_or_none(indices.loc[sid, "EBI"])
            if sid in indices.index and "EBI" in indices.columns
            else 0.0
        )
        for grp in profile_groups:
            label = GROUP_LABELS.get(grp, grp.replace("_", " "))
            ebi_c = _finite_or_none(profile.loc[sid, f"{grp}_ebi"])
            abund_c = (
                _finite_or_none(profile.loc[sid, f"{grp}_abundance"])
                if f"{grp}_abundance" in profile.columns
                else None
            )
            if ebi_c is not None:
                decomp_records.append(
                    {
                        "sample_id": sid_str,
                        "meta_group": mg,
                        "group_label": label,
                        "ebi_contribution": ebi_c,
                        "abundance": abund_c if abund_c is not None else 0.0,
                        "total_ebi": total_ebi if total_ebi is not None else 0.0,
                    }
                )

    # Scatter records (abundance vs EBI) and faceted boxplot records
    scatter_records = []
    indices_records = []
    plot_metrics = [m for m in PRIMARY_PLOT_METRICS if m in indices.columns]

    for sid, row in indices.iterrows():
        sid_str = str(sid)
        mg = group_lookup.get(sid_str, "All samples")
        ebi_v = _finite_or_none(row.get("EBI"))
        ab_v = _finite_or_none(row.get("eskape_abundance"))
        if ebi_v is not None and ab_v is not None:
            scatter_records.append(
                {
                    "sample_id": sid_str,
                    "meta_group": mg,
                    "EBI": ebi_v,
                    "EBI_normalized": _finite_or_none(row.get("EBI_normalized")),
                    "eskape_abundance": ab_v,
                    "mean_intrinsic_weight": _finite_or_none(row.get("mean_intrinsic_weight")),
                    "qc_eskape_species_fraction": _finite_or_none(
                        row.get("qc_eskape_species_fraction")
                    ),
                }
            )
        for m in plot_metrics:
            val = _finite_or_none(row.get(m))
            if val is not None:
                indices_records.append(
                    {
                        "sample_id": sid_str,
                        "meta_group": mg,
                        "metric": m,
                        "value": val,
                    }
                )

    # KPI values
    ebi_series = pd.to_numeric(indices["EBI"], errors="coerce").dropna()
    median_ebi = f"{ebi_series.median():.4f}" if not ebi_series.empty else "NA"
    if not ebi_series.empty:
        prev = 100.0 * (ebi_series > 0).mean()
        eskape_prevalence = f"{prev:.1f}%"
    else:
        eskape_prevalence = "NA"

    sp_series = (
        pd.to_numeric(indices["qc_eskape_species_fraction"], errors="coerce").dropna()
        if "qc_eskape_species_fraction" in indices.columns
        else pd.Series(dtype=float)
    )
    median_species_frac = f"{100.0 * sp_series.median():.1f}%" if not sp_series.empty else "NA"

    total_features = len(mapping) if mapping is not None else 0
    resolution_counts = {}
    if mapping is not None and "Resolution" in mapping.columns:
        resolution_counts = mapping["Resolution"].value_counts().to_dict()

    sens_records, sens_corrs = (
        _sensitivity_summary(sensitivity_table, group_lookup)
        if sensitivity_table is not None
        else ([], [])
    )

    preview_cols = [
        c
        for c in (
            "EBI",
            "EBI_normalized",
            "eskape_abundance",
            "eskape_richness",
            "mean_intrinsic_weight",
            "qc_depth",
            "qc_eskape_species_fraction",
        )
        if c in indices.columns
    ]
    indices_preview_html = (
        indices[preview_cols].head(25).round(4).to_html(classes="table", border=0)
    )

    env = jinja2.Environment(
        loader=jinja2.FileSystemLoader(ASSET_DIR),
        autoescape=jinja2.select_autoescape(["html"]),
    )
    template = env.get_template("index.html")
    html = template.render(
        total_samples=len(indices),
        total_features=total_features,
        median_ebi=median_ebi,
        eskape_prevalence=eskape_prevalence,
        median_species_frac=median_species_frac,
        has_mapping=mapping is not None,
        has_sensitivity=sensitivity_table is not None,
        qc_rows=_qc_summary(indices),
        resolution_counts=resolution_counts,
        group_column=group_column,
        subject_column=subject_column,
        unit_label=unit_label,
        fdr_alpha=FDR_ALPHA,
        stats_results=stats_results,
        sensitivity_corrs=sens_corrs,
        active_weights_rows=_active_weights_summary(mapping),
        indices_table_html=indices_preview_html,
        decomp_json=_json_for_script(decomp_records),
        scatter_json=_json_for_script(scatter_records),
        indices_json=_json_for_script(indices_records),
        sensitivity_json=_json_for_script(sens_records),
        color_map_json=_json_for_script(color_map_active),
        has_group_json=_json_for_script(bool(group_column)),
    )

    with open(os.path.join(output_dir, "index.html"), "w", encoding="utf-8") as fh:
        fh.write(html)
