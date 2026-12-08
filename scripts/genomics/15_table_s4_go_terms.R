#!/usr/bin/env Rscript
# 15_table_s4_go_terms.R
#
# Supplementary Table S4: GO terms enriched at nominal p < 0.05 in the O-vs-O
# candidate set (Gowinda), for both candidate-set definitions (FWER 0.05 and
# FWER 0.01). One row per term and candidate set, with a `fwer` column; a term
# enriched in both sets appears twice. FDR is Gowinda's simulation-based FDR.
# FoldEnrichment is the observed number of candidate genes over the Gowinda
# simulated average.
#
# Inputs (results/gowinda/, from 07_go_enrichment.R):
#   gowinda_OvsO_005.tsv   (FWER 0.05 candidate set)
#   gowinda_OvsO_001.tsv   (FWER 0.01 candidate set)
# Output:
#   results/supplementary_tables/S4_go_terms.csv
#
# Run after 07_go_enrichment.R, from the project root.

suppressPackageStartupMessages({ library(org.Dm.eg.db); library(AnnotationDbi) })

NormFB <- function(x) paste0("FBgn", sprintf("%07d", as.integer(gsub("\\D", "", x))))
FbToSym <- function(gene_ids) {
  fb  <- NormFB(strsplit(gene_ids, ",")[[1]])
  sym <- suppressMessages(
    AnnotationDbi::mapIds(org.Dm.eg.db, keys = fb, column = "SYMBOL",
                          keytype = "FLYBASE", multiVals = "first"))
  paste(ifelse(is.na(sym), fb, sym), collapse = ", ")
}

# Read one Gowinda TSV, keep the nominal-significant (raw p < 0.05) terms, and
# tag them with the FWER threshold that defined the candidate set.
NominalRows <- function(path, fwer) {
  g <- read.delim(path, stringsAsFactors = FALSE)
  g <- g[g$pvalue < 0.05, , drop = FALSE]
  if (nrow(g) == 0) return(NULL)
  data.frame(
    ID             = g$ID,
    Description    = g$Description,
    fwer           = fwer,
    Count          = g$Count,
    FoldEnrichment = ifelse(g$sim_avg_genes > 0,
                            round(g$Count / g$sim_avg_genes, 2), NA_real_),
    p.value        = signif(g$pvalue, 3),
    p.adjust       = signif(g$p.adjust, 3),
    genes          = vapply(g$gene_ids, FbToSym, character(1)),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

out <- rbind(
  NominalRows("results/gowinda/gowinda_OvsO_005.tsv", 0.05),
  NominalRows("results/gowinda/gowinda_OvsO_001.tsv", 0.01)
)

# Order: strongest terms first (by their best FDR across the two sets), each
# term's rows kept adjacent, FWER 0.05 listed before 0.01.
best <- tapply(out$p.adjust, out$ID, min)
out <- out[order(best[out$ID], out$ID, -out$fwer), ]
rownames(out) <- NULL

dir.create("results/supplementary_tables", showWarnings = FALSE, recursive = TRUE)
out_path <- "results/supplementary_tables/S4_go_terms.csv"
write.csv(out, out_path, row.names = FALSE)
message(sprintf(
  "[15] Wrote %s (%d rows | FWER005: %d terms, %d FDR-sig | FWER001: %d terms, %d FDR-sig)",
  out_path, nrow(out),
  sum(out$fwer == 0.05), sum(out$fwer == 0.05 & out$p.adjust < 0.05),
  sum(out$fwer == 0.01), sum(out$fwer == 0.01 & out$p.adjust < 0.05)))
