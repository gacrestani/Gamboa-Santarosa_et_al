#!/usr/bin/env Rscript
# 17_table_s6_cross_study_overlap.R
#
# Supplementary Table S6: cross-study comparison table. Stacks the gene-level and
# pathway-level (GO BP + KEGG) overlap-significance results into one tidy table
# with a `level` column, so the gene-vs-process dissociation (candidate targets
# differ across studies, but the enriched processes converge) is readable in one
# place. Study-pair labels are harmonized to "This study x <Study>". The GO-BP
# pairwise rows carry the mean within-term gene Jaccard: a significant fold with
# a low Jaccard = same process through different genes.
#
# Inputs (results/cross_study_enrichment/, from 08_cross_study_enrichment.R
# and 09_cross_study_convergence.R):
#   overlap_significance.tsv          gene-level overlap (hypergeom + Monte Carlo)
#   pathway_overlap_significance.tsv  GO BP + KEGG term-set overlap
#   shared_terms_genes.tsv            within-term gene Jaccard (for GO BP rows)
# Output:
#   results/supplementary_tables/S6_cross_study_overlap.csv
#
# Run: Rscript scripts/genomics/17_table_s6_cross_study_overlap.R

suppressPackageStartupMessages({ library(dplyr); library(readr) })

in_dir   <- "results/cross_study_enrichment"
out_path <- "results/supplementary_tables/S6_cross_study_overlap.csv"

# --- gene level -------------------------------------------------------------
gene <- read_tsv(file.path(in_dir, "overlap_significance.tsv"),
                 show_col_types = FALSE) |>
  transmute(
    level      = "Gene",
    criterion  = recode(threshold,
                        FWER_0.05  = "FWER 0.05", FWER_0.01 = "FWER 0.01",
                        FWER_0.001 = "FWER 0.001", `n/a` = "n/a"),
    comparison = gsub("Ours", "This study", comparison),
    set1, set2, set3, universe, observed, expected,
    fold       = fold_enrichment, p_value, method)

# --- pathway level (GO BP + KEGG) ------------------------------------------
path <- read_tsv(file.path(in_dir, "pathway_overlap_significance.tsv"),
                 show_col_types = FALSE) |>
  transmute(
    level      = recode(level, GO_BP = "GO-BP", KEGG = "KEGG"),
    criterion  = recode(criterion, `nominal_p<0.05` = "nominal P<0.05",
                        `FDR<0.05` = "FDR<0.05"),
    comparison,
    set1, set2, set3, universe, observed, expected, fold, p_value,
    method     = ifelse(grepl(" x .* x ", comparison),
                        "monte_carlo_B10000", "hypergeometric"))

combined <- bind_rows(gene, path) |>
  mutate(go_within_term_gene_jaccard = NA_real_)

# --- attach mean within-term gene Jaccard to GO-BP pairwise rows -----------
st_path <- file.path(in_dir, "shared_terms_genes.tsv")
if (file.exists(st_path)) {
  st <- suppressWarnings(read_tsv(st_path, show_col_types = FALSE))
  jac_col <- c("This study x Fabian" = "jac_This_Fabian",
               "This study x Carnes" = "jac_This_Carnes",
               "Fabian x Carnes"     = "jac_Fabian_Carnes")
  mean_jac <- function(cmp) {
    sg <- st[st$level == "GO_BP", ]
    a  <- sub(" x .*", "", cmp); b <- sub(".* x ", "", cmp)
    sub_rows <- sg[grepl(a, sg$enriched_in, fixed = TRUE) &
                   grepl(b, sg$enriched_in, fixed = TRUE), ]
    if (nrow(sub_rows) == 0) NA_real_
    else round(mean(sub_rows[[jac_col[[cmp]]]], na.rm = TRUE), 3)
  }
  is_go_pair <- combined$level == "GO-BP" &
                combined$criterion == "nominal P<0.05" &
                !grepl(" x .* x ", combined$comparison)
  combined$go_within_term_gene_jaccard[is_go_pair] <-
    vapply(combined$comparison[is_go_pair], mean_jac, numeric(1))
} else {
  warning("shared_terms_genes.tsv not found; Jaccard column left as NA")
}

# --- order for readability --------------------------------------------------
lvl_order  <- c("Gene", "GO-BP", "KEGG")
crit_order <- c("FWER 0.05", "FWER 0.01", "FWER 0.001", "n/a",
                "nominal P<0.05", "FDR<0.05")
cmp_order  <- c("This study x Carnes", "This study x Fabian",
                "Fabian x Carnes", "This study x Fabian x Carnes")
combined <- combined |>
  mutate(level      = factor(level, lvl_order),
         criterion  = factor(criterion, crit_order),
         comparison = factor(comparison, cmp_order)) |>
  arrange(level, criterion, comparison) |>
  mutate(across(c(level, criterion, comparison), as.character))

dir.create("results/supplementary_tables", showWarnings = FALSE, recursive = TRUE)
write.csv(combined, out_path, row.names = FALSE)

cat("\n=== Cross-study overlap significance (one table) ===\n")
print(as.data.frame(combined[, c("level", "criterion", "comparison",
                                 "observed", "expected", "fold", "p_value",
                                 "go_within_term_gene_jaccard")]),
      row.names = FALSE, digits = 3)
message(sprintf("\n[17] Done. Wrote %s (%d rows)", out_path, nrow(combined)))
