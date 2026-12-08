#!/usr/bin/env Rscript
# 18_table_s7_shared_terms.R
#
# Supplementary Table S7: cross-study shared enriched terms. One row per GO-BP
# term or KEGG pathway enriched (nominal p < 0.05) in >= 2 of the three studies
# -- This study (FWER 0.05 candidate set), Fabian, Carnes. Built from the
# shared_terms_genes.tsv of 09_cross_study_convergence.R and augmented with each study's enrichment p-value, the
# number of sharing studies, a mean within-term gene Jaccard across the sharing
# study pairs, and the genes common to the sharing studies. Documents the
# "same process, different genes" cross-study convergence. FWER 0.05 throughout.
#
# Inputs (results/cross_study_enrichment/):
#   shared_terms_genes.tsv
#   our_GO_BP_FWER005.tsv fabian_GO_BP.tsv carnes_GO_BP.tsv
#   our_KEGG_FWER005.tsv  fabian_KEGG.tsv  carnes_KEGG.tsv
# Output:
#   results/supplementary_tables/S7_shared_terms.csv
#
# Run: Rscript scripts/genomics/18_table_s7_shared_terms.R

in_dir <- "results/cross_study_enrichment"
rd <- function(f) read.delim(file.path(in_dir, f), stringsAsFactors = FALSE, quote = "")

s <- rd("shared_terms_genes.tsv")

# --- per-study, per-level nominal enrichment p-value (keyed by term ID) -------
pval_tab <- list(
  "This study" = list(GO_BP = rd("our_GO_BP_FWER005.tsv"), KEGG = rd("our_KEGG_FWER005.tsv")),
  "Fabian"     = list(GO_BP = rd("fabian_GO_BP.tsv"),      KEGG = rd("fabian_KEGG.tsv")),
  "Carnes"     = list(GO_BP = rd("carnes_GO_BP.tsv"),      KEGG = rd("carnes_KEGG.tsv")))
p_of <- function(study, level, id) {
  d <- pval_tab[[study]][[level]]
  d$pvalue[match(id, d$ID)]
}
s$p_This_study <- signif(mapply(function(l, i) p_of("This study", l, i), s$level, s$ID), 3)
s$p_Fabian     <- signif(mapply(function(l, i) p_of("Fabian",     l, i), s$level, s$ID), 3)
s$p_Carnes     <- signif(mapply(function(l, i) p_of("Carnes",     l, i), s$level, s$ID), 3)

# --- n_studies, sharing-pair mean Jaccard, genes common to sharing studies ---
pairs <- list(c("This study", "Fabian", "jac_This_Fabian"),
              c("This study", "Carnes", "jac_This_Carnes"),
              c("Fabian",     "Carnes", "jac_Fabian_Carnes"))
gene_col <- c("This study" = "genes_This", "Fabian" = "genes_Fabian", "Carnes" = "genes_Carnes")
split_genes <- function(x) {
  x <- trimws(x); if (length(x) == 0 || is.na(x) || !nzchar(x)) character(0) else strsplit(x, ",")[[1]]
}

s$n_studies      <- vapply(strsplit(s$enriched_in, ";\\s*"), length, integer(1))
s$mean_jaccard   <- NA_real_
s$n_shared_genes <- 0L
s$shared_genes   <- ""
for (i in seq_len(nrow(s))) {
  who <- trimws(strsplit(s$enriched_in[i], ";")[[1]])
  jv  <- unlist(lapply(pairs, function(p) if (all(p[1:2] %in% who)) s[[p[3]]][i] else NA_real_))
  s$mean_jaccard[i] <- round(mean(jv, na.rm = TRUE), 3)
  gl <- lapply(who, function(st) split_genes(s[[gene_col[[st]]]][i]))
  sh <- if (length(gl)) Reduce(intersect, gl) else character(0)
  s$n_shared_genes[i] <- length(sh)
  s$shared_genes[i]   <- paste(sh, collapse = ", ")
}

# Readability: ", " separators in the per-study gene lists.
for (col in gene_col) s[[col]] <- gsub(",", ", ", s[[col]], fixed = TRUE)

# --- assemble and write ------------------------------------------------------
names(s)[names(s) == "pathway"] <- "term"
col_order <- c("level", "ID", "term", "enriched_in", "n_studies",
               "p_This_study", "p_Fabian", "p_Carnes",
               "mean_jaccard", "jac_This_Fabian", "jac_This_Carnes", "jac_Fabian_Carnes",
               "n_This", "n_Fabian", "n_Carnes", "n_shared_genes", "shared_genes",
               "genes_This", "genes_Fabian", "genes_Carnes")
out <- s[, col_order]

# Three-way terms first, then most gene-disjoint (lowest mean Jaccard) first.
out <- out[order(-out$n_studies, out$mean_jaccard, out$term), ]
rownames(out) <- NULL

dir.create("results/supplementary_tables", showWarnings = FALSE, recursive = TRUE)
out_path <- "results/supplementary_tables/S7_shared_terms.csv"
write.csv(out, out_path, row.names = FALSE)
message(sprintf("[18] Wrote %s (%d terms | GO_BP %d, KEGG %d | three-way %d, two-way %d)",
                out_path, nrow(out), sum(out$level == "GO_BP"), sum(out$level == "KEGG"),
                sum(out$n_studies == 3), sum(out$n_studies == 2)))
