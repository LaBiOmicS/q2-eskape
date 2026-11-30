#!/usr/bin/env Rscript
# Reproducible extraction of EUCAST Expected Resistant Phenotypes intrinsic
# resistance weights for ESKAPE (+ E. coli for ESKAPEE) from the R AMR package.
#
# Usage:
#   Rscript scripts/extract_eucast_weights.R q2_eskape/data/eucast_intrinsic_weights.tsv
#
# Methodology:
#   1. Species-level weight (P_EUCAST, species): number of distinct primary
#      antimicrobial classes (first element of AMR::antimicrobials$group) to
#      which the target species is intrinsically resistant in
#      AMR::intrinsic_resistant (derived from EUCAST Expected Resistant
#      Phenotypes v1.2).
#   2. Genus-level weight (P_EUCAST, genus): conservative consensus computed
#      as the intersection of intrinsically resistant antimicrobial classes
#      across all taxonomically accepted species of that genus present in
#      AMR::intrinsic_resistant.

suppressPackageStartupMessages({
  library(AMR)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
out_path <- if (length(args) >= 1) args[1] else "q2_eskape/data/eucast_intrinsic_weights.tsv"

amr_ver <- as.character(packageVersion("AMR"))

# Map each antibiotic name in AMR::antimicrobials to its primary class
ab_map <- AMR::antimicrobials |>
  mutate(primary_class = vapply(group, function(g) g[[1]], character(1))) |>
  select(antibiotic = name, primary_class) |>
  distinct()

# Filter accepted bacterial species for genus-level consensus
accepted_species <- AMR::microorganisms |>
  filter(status == "accepted", rank == "species") |>
  select(microorganism = fullname, genus) |>
  distinct()

ir <- AMR::intrinsic_resistant |>
  inner_join(ab_map, by = "antibiotic")

species_summary <- function(mo_name) {
  sub <- ir |> filter(microorganism == mo_name)
  if (nrow(sub) == 0) {
    stop("Species not found in AMR::intrinsic_resistant: ", mo_name)
  }
  classes <- sort(unique(sub$primary_class))
  list(
    weight_classes = length(classes),
    weight_agents = length(unique(sub$antibiotic)),
    resistant_classes = paste(classes, collapse = "; ")
  )
}

genus_consensus <- function(genus_name) {
  sp_in_genus <- accepted_species |>
    filter(genus == genus_name) |>
    pull(microorganism)
  sub <- ir |> filter(microorganism %in% sp_in_genus)
  present_sp <- unique(sub$microorganism)
  if (length(present_sp) == 0) {
    stop("No accepted species found in AMR::intrinsic_resistant for genus: ", genus_name)
  }
  per_sp_classes <- lapply(present_sp, function(sp) {
    unique(sub$primary_class[sub$microorganism == sp])
  })
  per_sp_agents <- lapply(present_sp, function(sp) {
    unique(sub$antibiotic[sub$microorganism == sp])
  })
  shared_classes <- sort(Reduce(intersect, per_sp_classes))
  shared_agents <- sort(Reduce(intersect, per_sp_agents))
  list(
    weight_classes = length(shared_classes),
    weight_agents = length(shared_agents),
    resistant_classes = paste(shared_classes, collapse = "; ")
  )
}

specs <- tibble::tribble(
  ~eskape_group,             ~taxon,                    ~level,    ~panel,    ~eucast_rule_source,
  "Enterococcus_faecium",    "Enterococcus faecium",    "species", "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 4 (Gram-positive + E. faecium)",
  "Enterococcus_faecium",    "Enterococcus",            "genus",   "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 4 (Gram-positive genus consensus)",
  "Staphylococcus_aureus",   "Staphylococcus aureus",   "species", "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 4 (Gram-positive + S. aureus)",
  "Staphylococcus_aureus",   "Staphylococcus",          "genus",   "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 4 (Gram-positive genus consensus)",
  "Klebsiella_pneumoniae",   "Klebsiella pneumoniae",   "species", "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 1 (Enterobacterales + K. pneumoniae complex)",
  "Klebsiella_pneumoniae",   "Klebsiella",              "genus",   "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 1 (Enterobacterales genus consensus)",
  "Acinetobacter_baumannii", "Acinetobacter baumannii", "species", "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 2 (Non-fermenters + A. baumannii group)",
  "Acinetobacter_baumannii", "Acinetobacter",           "genus",   "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 2 (Non-fermenters genus consensus)",
  "Pseudomonas_aeruginosa",  "Pseudomonas aeruginosa",  "species", "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 2 (Non-fermenters + P. aeruginosa)",
  "Pseudomonas_aeruginosa",  "Pseudomonas",             "genus",   "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 2 (Non-fermenters genus consensus)",
  "Enterobacter_spp",        "Enterobacter cloacae",    "species", "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 1 (Enterobacterales + E. cloacae complex)",
  "Enterobacter_spp",        "Enterobacter",            "genus",   "ESKAPE",  "EUCAST Expected Resistant Phenotypes v1.2, Table 1 (Enterobacterales genus consensus)",
  "Escherichia_coli",        "Escherichia coli",        "species", "ESKAPEE", "EUCAST Expected Resistant Phenotypes v1.2, Table 1 (Enterobacterales baseline)",
  "Escherichia_coli",        "Escherichia",             "genus",   "ESKAPEE", "EUCAST Expected Resistant Phenotypes v1.2, Table 1 (Enterobacterales genus consensus)"
)

rows <- lapply(seq_len(nrow(specs)), function(i) {
  row <- specs[i, ]
  res <- if (row$level == "species") {
    species_summary(row$taxon)
  } else {
    genus_consensus(row$taxon)
  }
  tibble::tibble(
    eskape_group = row$eskape_group,
    taxon = row$taxon,
    level = row$level,
    panel = row$panel,
    weight_classes = res$weight_classes,
    weight_agents = res$weight_agents,
    eucast_version = "1.2 (2023-01-13)",
    amr_version = amr_ver,
    eucast_rule_source = row$eucast_rule_source,
    resistant_classes = res$resistant_classes
  )
})

out_df <- bind_rows(rows)
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write.table(out_df, file = out_path, sep = "\t", row.names = FALSE, quote = FALSE)
message("Wrote ", nrow(out_df), " EUCAST weight entries (AMR ", amr_ver, ") to ", out_path)
