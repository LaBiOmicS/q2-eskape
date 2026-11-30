# `q2-eskape`

**ESKAPE Burden Index (EBI) for 16S rRNA data — a QIIME 2 plugin**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![QIIME 2](https://img.shields.io/badge/QIIME%202-2024.10%20%7C%202026.10-purple.svg)](https://qiime2.org)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org)
[![Website](https://img.shields.io/badge/website-labiomics.github.io%2Fq2--eskape-b2351f.svg)](https://labiomics.github.io/q2-eskape/)

`q2-eskape` translates 16S rRNA amplicon taxonomic profiles into the **ESKAPE Burden Index (EBI)**, a quantitative structural-pharmacological indicator of high-risk bacterial reservoirs focused on the six ESKAPE priority groups (*Enterococcus faecium*, *Staphylococcus aureus*, *Klebsiella pneumoniae*, *Acinetobacter baumannii*, *Pseudomonas aeruginosa*, and *Enterobacter* spp.), with an optional extension to **ESKAPEE** (*Escherichia coli*, `--p-include-ecoli`).

> **Research use only.** The EBI summarizes the relative burden of ESKAPE taxonomic reservoirs weighted by *intrinsic* (expected) antimicrobial resistance barriers defined by EUCAST. It does **not** detect acquired resistance determinants (e.g., MRSA *mecA*, VRE *vanA/B*, ESBLs, carbapenemases) and is not a clinical susceptibility or diagnostic test.

---

## 1. Mathematical formulation

For each sample (library), the ESKAPE Burden Index is computed as the weighted sum over all ASVs assigned to the active ESKAPE (or ESKAPEE) panel:

$$\text{EBI}_{\text{sample}} = \sum_{i \in \text{ESKAPE}} \left( A_i \times P_{\text{EUCAST}, i} \times w_{\text{res}, i} \right)$$

where:

* **$A_i \in [0, 1]$** — Relative abundance of ASV $i$ in the total microbial community of the sample (computed from raw counts in `FeatureTable[Frequency]`).
* **$P_{\text{EUCAST}, i}$** — Intrinsic resistance weight derived from **EUCAST Expected Resistant Phenotypes v1.2 (January 2023)** via the R **`AMR`** package (`v3.1.0.9031`, `AMR::intrinsic_resistant` + `AMR::antimicrobials`). By default (`--p-weight-basis classes`), $P_{\text{EUCAST}, i}$ is the number of distinct primary antimicrobial classes (`AMR::antimicrobials$group[[1]]`) to which the taxon is intrinsically resistant. An alternative `--p-weight-basis agents` mode counts individual antimicrobial agents.
* **$w_{\text{res}, i} \in [0, 1]$** — Taxonomic resolution attenuation factor addressing the species-level limitation of short-read 16S rRNA sequencing:
  * **$w_{\text{res}} = 1.0$** for reliable species-level assignments (applying the species-specific EUCAST weight);
  * **$w_{\text{res}} = 0.5$** (configurable via `--p-genus-weight`) for genus-only assignments, paired with the **conservative genus-consensus EUCAST weight** (the intersection of intrinsically resistant classes shared by all accepted species of that genus in `AMR::intrinsic_resistant`).

The plugin also reports `EBI_normalized` ($\text{EBI} / P_{\max} \in [0, 1]$), separate `EBI_species` and `EBI_genus` components, unweighted `eskape_abundance`, `eskape_richness`, `mean_intrinsic_weight` ($\text{EBI} / \sum A_i$), and per-sample quality-control columns (`qc_depth`, `qc_eskape_reads`, `qc_eskape_species_fraction`, `qc_low_confidence_fraction`, `qc_congener_fraction`).

---

## 2. Built-in EUCAST / `AMR` intrinsic resistance weights

Generated reproducibly from `AMR v3.1.0.9031` (EUCAST Expected Resistant Phenotypes v1.2, 2023-01-13) via [`scripts/extract_eucast_weights.R`](scripts/extract_eucast_weights.R):

| ESKAPE group | Panel | Species-level $P_{\text{EUCAST}}$ (classes / agents) | Genus-consensus $P_{\text{EUCAST}}$ (classes / agents) | Effective weight at $w_{\text{genus}} = 0.5$ | EUCAST v1.2 rule basis |
|---|---|---:|---:|---:|---|
| *Pseudomonas aeruginosa* | ESKAPE | **18** / 104 | **11** / 76 | 5.5 | Table 2 (Non-fermenters + *P. aeruginosa*) |
| *Acinetobacter baumannii* | ESKAPE | **18** / 87 | **11** / 76 | 5.5 | Table 2 (Non-fermenters + *A. baumannii* group) |
| *Enterococcus faecium* | ESKAPE | **16** / 174 | **4** / 5 | 2.0 | Table 4 (Gram-positive + *E. faecium*) |
| *Enterobacter* spp. (*E. cloacae* complex) | ESKAPE | **12** / 61 | **9** / 52 | 4.5 | Table 1 (Enterobacterales + *E. cloacae* complex) |
| *Klebsiella pneumoniae* | ESKAPE | **10** / 55 | **9** / 52 | 4.5 | Table 1 (Enterobacterales + *K. pneumoniae* complex) |
| *Staphylococcus aureus* | ESKAPE | **5** / 6 | **4** / 5 | 2.0 | Table 4 (Gram-positive + *S. aureus*) |
| *Escherichia coli* | ESKAPEE | **9** / 52 | **9** / 52 | 4.5 | Table 1 (Enterobacterales baseline) |

### Taxonomic database handling (SILVA, Greengenes2, GTDB, RDP)

* **Clade suffixes**: Automatically strips GTDB/Greengenes2 and SILVA suffixes (`Pseudomonas_E` → `Pseudomonas`, `Enterococcus_B` → `Enterococcus`, `coli_D` → `coli`).
* **Placeholders**: Uninformative labels (`uncultured`, `metagenome`, `Pseudomonas sp.`, `s__`) safely resolve at genus level rather than creating spurious species hits.
* **Named non-target congeners**: Explicitly classified non-ESKAPE species inside an ESKAPE genus (e.g., *Staphylococcus epidermidis*, *Enterococcus faecalis*, *Pseudomonas putida*, *Klebsiella oxytoca*, *Acinetobacter lwoffii*) are **excluded** from EBI and tracked transparently as `Resolution = non-target-congener` (`qc_congener_fraction`).
* **EUCAST species complexes** (`--p-include-species-complexes`, default `True`): Closely related members indistinguishable on short 16S amplicons (*Enterobacter cloacae* complex, *Klebsiella pneumoniae* complex, *Acinetobacter baumannii–pittii–nosocomialis* group) map to their shared EUCAST profile.
* **Multi-species slash labels**: Concordant labels (e.g., `Klebsiella pneumoniae/variicola`) stay at species level; mixed target/non-target labels (e.g., `Staphylococcus aureus/epidermidis`) are conservatively attenuated to genus level.
* **SILVA `Escherichia-Shigella`**: In `--p-include-ecoli` (ESKAPEE) mode, maps to the *Escherichia* genus consensus with an explicit provenance note in `mapping`.

---

## 3. Installation

Install into an existing QIIME 2 environment (tested on QIIME 2 2024.10 and 2026.10):

```bash
conda activate qiime2-2026.10
pip install --no-deps git+https://github.com/LaBiOmicS/q2-eskape.git
qiime dev refresh-cache
qiime eskape --help
```

For local development:

```bash
git clone https://github.com/LaBiOmicS/q2-eskape.git
cd q2-eskape
pip install -e . --no-deps
qiime dev refresh-cache
pytest -v && flake8
```

---

## 4. Usage

### 4.1 Compute the ESKAPE Burden Index (`compute-ebi`)

```bash
qiime eskape compute-ebi \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-genus-weight 0.5 \
  --p-min-confidence 0.7 \
  --o-indices ebi-indices.qza \
  --o-profile eskape-profile.qza \
  --o-mapping eskape-mapping.qza
```

Optional flags:
* `--p-include-ecoli` — extend from ESKAPE (6 groups) to ESKAPEE (7 groups, adding *E. coli*).
* `--p-enterobacter-genus-weight 1.0` — override $w_{\text{res}}$ specifically for genus-level *Enterobacter* spp.
* `--p-no-include-species-complexes` — restrict species matches strictly to the single canonical species name.
* `--p-weight-basis agents` — weight by individual antimicrobial agents instead of primary classes.
* `--i-custom-weights custom-weights.qza` — import and apply a custom `EucastWeights` TSV (`eskape_group`, `taxon`, `level`, `weight`).

### 4.2 Sensitivity to taxonomic attenuation (`sensitivity`)

Evaluates stability of EBI values and sample rankings across a grid of genus attenuation factors $w_{\text{res}} \in [0, 1]$:

```bash
qiime eskape sensitivity \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-grid "0.0,0.25,0.5,0.75,1.0" \
  --o-sensitivity-table ebi-sensitivity.qza
```

### 4.3 Interactive offline summary dashboard (`summarize`)

```bash
qiime eskape summarize \
  --i-indices ebi-indices.qza \
  --i-profile eskape-profile.qza \
  --i-mapping eskape-mapping.qza \
  --i-sensitivity-table ebi-sensitivity.qza \
  --m-metadata-file sample-metadata.tsv \
  --p-group-column zone \
  --p-subject-column surface_id \
  --o-visualization ebi-summary.qzv
```

Every output artifact (`EskapeIndices`, `EskapeProfile`, `EskapeMapping`, `EskapeSensitivity`) is also directly viewable as QIIME 2 metadata (e.g., `qiime metadata tabulate --m-input-file ebi-indices.qza --o-visualization ebi-indices.qzv`).

---

## 5. Reproducing the EUCAST weight table

```bash
Rscript scripts/extract_eucast_weights.R q2_eskape/data/eucast_intrinsic_weights.tsv
```

Requires R with the `AMR` and `dplyr` packages installed.

---

## 6. Citations

If you use `q2-eskape`, please cite:

* Rice LB (2008). *Federal Funding for the Study of Antimicrobial Resistance in Nosocomial Pathogens: No ESKAPE*. J Infect Dis 197(8):1079–1081. doi:[10.1086/533452](https://doi.org/10.1086/533452)
* Boucher HW et al. (2009). *Bad Bugs, No Drugs: No ESKAPE!* Clin Infect Dis 48(1):1–12. doi:[10.1086/595011](https://doi.org/10.1086/595011)
* EUCAST (2023). *Expected Resistant Phenotypes, Version 1.2 (January 2023)*.
* Berends MS et al. (2022). *AMR: An R Package for Working with Antimicrobial Resistance Data*. Journal of Statistical Software 104(3):1–31. doi:[10.18637/jss.v104.i03](https://doi.org/10.18637/jss.v104.i03)
