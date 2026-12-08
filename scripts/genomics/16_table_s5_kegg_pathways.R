#!/usr/bin/env Rscript
# 16_table_s5_kegg_pathways.R
#
# Supplementary Table S5: KEGG pathways enriched at nominal p < 0.05 in the
# O-vs-O candidate gene set, for both candidate-set definitions (FWER 0.05 and
# FWER 0.01). One row per pathway and candidate set, with a `fwer` column; a
# pathway enriched in both sets appears twice. The genes column lists the
# candidate genes behind each enrichment as FlyBase symbols, not the full
# pathway membership.
#
# Inputs:
#   results/cross_study_enrichment/our_KEGG_FWER005.tsv
#   results/cross_study_enrichment/our_KEGG_FWER001.tsv
#   (both from 08_cross_study_enrichment.R)
#
# Output:
#   results/supplementary_tables/S5_kegg_pathways.csv

suppressPackageStartupMessages({
  library(org.Dm.eg.db)
  library(AnnotationDbi)
})

EntrezToSymbols <- function(geneid) {
  ent <- strsplit(geneid, "/")[[1]]
  sym <- suppressMessages(
    AnnotationDbi::mapIds(org.Dm.eg.db, keys = ent, column = "SYMBOL",
                          keytype = "ENTREZID", multiVals = "first"))
  paste(ifelse(is.na(sym), ent, sym), collapse = ", ")
}

# Read one enrichKEGG TSV, keep the nominal-significant (raw p < 0.05) pathways,
# and tag them with the FWER threshold that defined the candidate set.
NominalRows <- function(path, fwer) {
  k <- read.delim(path, stringsAsFactors = FALSE)
  k <- k[k$pvalue < 0.05, , drop = FALSE]
  if (nrow(k) == 0) return(NULL)
  data.frame(
    ID             = k$ID,
    Description    = k$Description,
    category       = k$category,
    fwer           = fwer,
    Count          = k$Count,
    FoldEnrichment = round(k$FoldEnrichment, 2),
    p.value        = signif(k$pvalue, 3),
    p.adjust       = signif(k$p.adjust, 3),
    genes          = vapply(k$geneID, EntrezToSymbols, character(1)),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

out <- rbind(
  NominalRows("results/cross_study_enrichment/our_KEGG_FWER005.tsv", 0.05),
  NominalRows("results/cross_study_enrichment/our_KEGG_FWER001.tsv", 0.01)
)

# Order: strongest pathways first (by their best FDR across the two sets), each
# pathway's rows kept adjacent, FWER 0.05 listed before 0.01.
best <- tapply(out$p.adjust, out$ID, min)
out <- out[order(best[out$ID], out$ID, -out$fwer), ]
rownames(out) <- NULL

dir.create("results/supplementary_tables", showWarnings = FALSE, recursive = TRUE)
out_path <- "results/supplementary_tables/S5_kegg_pathways.csv"
write.csv(out, out_path, row.names = FALSE)
message(sprintf(
  "[16] Wrote %s (%d rows | FWER005: %d pathways, %d FDR-sig | FWER001: %d pathways, %d FDR-sig)",
  out_path, nrow(out),
  sum(out$fwer == 0.05), sum(out$fwer == 0.05 & out$p.adjust < 0.05),
  sum(out$fwer == 0.01), sum(out$fwer == 0.01 & out$p.adjust < 0.05)))
print(out[, c("ID", "Description", "fwer", "Count", "FoldEnrichment",
              "p.value", "p.adjust")],
      row.names = FALSE)
