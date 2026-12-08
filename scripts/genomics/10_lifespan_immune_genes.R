#!/usr/bin/env Rscript
# 10_lifespan_immune_genes.R
#
# From the focal O-vs-O significant-gene set (every row is significant at the
# permutation FWER 0.05 base threshold; see 06_annotate_snps.R), flag each
# gene by its association with two curated GO Biological Process terms:
#
#   GO:0008340  determination of adult lifespan
#   GO:0006955  immune response
#
# A gene "relates" to a term if it is annotated to that term or to any of its
# BP descendants (GOBPOFFSPRING).
# Output is a single consolidated table keeping only genes that hit at least
# one term, with in_lifespan / in_immune indicators and a category column
# (lifespan / immune / both).
#
# Inputs:
#   results/significant_genes/significant_genes_OvsO.tsv   (06_annotate_snps.R)
#
# Output:
#   results/go_intersections/lifespan_immune_genes_OvsO.tsv
#
# Run: Rscript scripts/genomics/10_lifespan_immune_genes.R

source("scripts/utils.R")

suppressPackageStartupMessages({
  library(org.Dm.eg.db)
  library(GO.db)
  library(AnnotationDbi)
})

dir.create("results/go_intersections", recursive = TRUE, showWarnings = FALSE)

# FlyBase IDs annotated to a BP term or any of its descendants. Operates on the
# BP DAG via GOBPOFFSPRING; pass a BP term ID.
GetGenesForGoTerm <- function(parent_go_id) {
  bp_offspring <- as.list(GOBPOFFSPRING)
  go_ids       <- c(parent_go_id, bp_offspring[[parent_go_id]])
  go_ids       <- go_ids[!is.na(go_ids)]

  annot <- suppressMessages(
    AnnotationDbi::select(org.Dm.eg.db,
                          keys     = go_ids,
                          columns  = "FLYBASE",
                          keytype  = "GO")
  )
  fb <- unique(annot$FLYBASE)
  fb[!is.na(fb)]
}

lifespan_fb <- GetGenesForGoTerm("GO:0008340")
immune_fb   <- GetGenesForGoTerm("GO:0006955")

# best_p kept as character so options(scipen) in utils.R doesn't reformat
# small p-values back to fixed decimal on write.
sig_genes <- read.table("results/significant_genes/significant_genes_OvsO.tsv",
                        header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE,
                        colClasses = c(best_p = "character"),
                        quote = "", comment.char = "")

# Harmonize stale FlyBase secondary IDs to current primaries before the GO joins
# (some candidate gene_ids, e.g. FBgn0040813 = Nplp2, are secondary IDs that the
# current GO annotation keys by their primary). gene_id itself is kept as
# annotated (it comes from the same dm6.ensGene TxDb used for gene ranges in
# 11_manhattan_lifespan_immune.R).
universe_fb <- unique(keys(org.Dm.eg.db, keytype = "FLYBASE"))
FB_S2P <- local({
  raw <- read.delim("data/external/flybase/fbgn_annotation_ID_fb_2026_01.tsv.gz",
                    header = FALSE, comment.char = "#", quote = "",
                    stringsAsFactors = FALSE, fill = TRUE,
                    col.names = c("symbol", "org", "primary", "secondary",
                                  "annot", "sec_annot"))
  raw <- raw[grepl("^FBgn[0-9]+$", raw$primary) & nzchar(raw$secondary), ]
  sec <- strsplit(raw$secondary, ",")
  setNames(rep(raw$primary, lengths(sec)), unlist(sec))
})
HarmonizePrimary <- function(ids) {
  stale      <- !(ids %in% universe_fb)
  mapped     <- FB_S2P[ids[stale]]
  ids[stale] <- ifelse(!is.na(mapped) & mapped %in% universe_fb, mapped, ids[stale])
  ids
}
sig_genes$primary_id  <- HarmonizePrimary(sig_genes$gene_id)
sig_genes$in_lifespan <- as.integer(sig_genes$primary_id %in% lifespan_fb)
sig_genes$in_immune   <- as.integer(sig_genes$primary_id %in% immune_fb)

hit <- sig_genes[sig_genes$in_lifespan == 1 | sig_genes$in_immune == 1, , drop = FALSE]

hit$category <- ifelse(hit$in_lifespan == 1 & hit$in_immune == 1, "both",
                ifelse(hit$in_lifespan == 1, "lifespan", "immune"))

hit$genename <- suppressMessages(
  AnnotationDbi::mapIds(org.Dm.eg.db,
                        keys    = hit$primary_id,
                        column  = "GENENAME",
                        keytype = "FLYBASE",
                        multiVals = "first")
)

# Fill symbols left blank because the raw gene_id was a stale secondary ID.
blank <- is.na(hit$symbol) | !nzchar(hit$symbol)
if (any(blank))
  hit$symbol[blank] <- suppressMessages(
    AnnotationDbi::mapIds(org.Dm.eg.db, keys = hit$primary_id[blank],
                          column = "SYMBOL", keytype = "FLYBASE", multiVals = "first"))

out <- hit[, c("gene_id", "symbol", "genename", "CHROM", "POS_min", "POS_max",
               "n_snps", "best_p", "sig_001", "in_lifespan", "in_immune", "category")]
out <- out[order(factor(out$category, levels = c("both", "lifespan", "immune")),
                 out$best_p), ]

out_path <- "results/go_intersections/lifespan_immune_genes_OvsO.tsv"
write.table(out, out_path, sep = "\t", row.names = FALSE, quote = FALSE)

message(sprintf(
  "[10] Wrote %s (%d / %d FWER 0.05 genes: %d lifespan, %d immune, %d both)",
  out_path, nrow(out), nrow(sig_genes),
  sum(out$in_lifespan), sum(out$in_immune),
  sum(out$category == "both")))
print(out[, c("symbol", "genename", "category", "best_p")], row.names = FALSE)
