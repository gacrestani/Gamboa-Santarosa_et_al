#!/usr/bin/env Rscript
# 14_table_s3_candidate_genes.R
#
# Supplementary Table S3: per-gene annotation of the O-vs-O candidates. One row
# per gene significant at the permutation FWER 0.05 threshold.
#
# Columns:
#   identity      gene_id symbol genename CHROM POS_min POS_max
#   significance  n_snps best_p sig_005 sig_001 sig_0001
#   GO traits     in_lifespan in_immune        (GO:0008340 / GO:0006955 + offspring)
#   cross-study   in_carnes in_fabian
#
# Inputs:
#   results/significant_genes/significant_genes_OvsO.tsv           (06_annotate_snps.R)
#   data/external/flybase/fbgn_annotation_ID_fb_2026_01.tsv.gz
#   results/cross_study_enrichment/gene_overlap_three_way_FWER005.tsv  (08_cross_study_enrichment.R)
#
# Output:
#   results/supplementary_tables/S3_candidate_genes.csv

suppressPackageStartupMessages({
  library(org.Dm.eg.db)
  library(GO.db)
  library(AnnotationDbi)
})

CSE <- "results/cross_study_enrichment"

# --- 1. Base candidate table -------------------------------------------------
# best_p stays character so options(scipen) never reformats e-notation.
genes <- read.table("results/significant_genes/significant_genes_OvsO.tsv",
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                    colClasses = c(best_p = "character"),
                    quote = "", comment.char = "")

# --- 1b. Harmonize stale FlyBase IDs to current primaries --------------------
# Some candidate gene_ids are FlyBase secondary IDs (e.g. FBgn0259234, now merged
# into FBgn0287478 = Camta) that org.Dm.eg.db and the cross-study tables key by
# their current primary. Map each gene_id to its current primary so every
# membership join below compares IDs in one space.
# gene_id itself stays as annotated (table keeps one row per candidate gene).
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
genes$primary_id <- HarmonizePrimary(genes$gene_id)

genes$genename <- suppressMessages(
  AnnotationDbi::mapIds(org.Dm.eg.db, keys = genes$primary_id, column = "GENENAME",
                        keytype = "FLYBASE", multiVals = "first"))

# Fill symbols left blank because the raw gene_id was a stale secondary ID.
blank <- is.na(genes$symbol) | !nzchar(genes$symbol)
if (any(blank))
  genes$symbol[blank] <- suppressMessages(
    AnnotationDbi::mapIds(org.Dm.eg.db, keys = genes$primary_id[blank],
                          column = "SYMBOL", keytype = "FLYBASE", multiVals = "first"))

# --- 2. GO trait membership (term + BP offspring) ----------------------------
GoTermGenes <- function(parent_go_id) {
  go_ids <- c(parent_go_id, as.list(GOBPOFFSPRING)[[parent_go_id]])
  go_ids <- go_ids[!is.na(go_ids)]
  fb <- suppressMessages(
    AnnotationDbi::select(org.Dm.eg.db, keys = go_ids, columns = "FLYBASE",
                          keytype = "GO"))$FLYBASE
  unique(fb[!is.na(fb)])
}
genes$in_lifespan <- as.integer(genes$primary_id %in% GoTermGenes("GO:0008340"))
genes$in_immune   <- as.integer(genes$primary_id %in% GoTermGenes("GO:0006955"))

# --- 3. Cross-study membership -----------------------------------------------
ov <- read.delim(file.path(CSE, "gene_overlap_three_way_FWER005.tsv"),
                 stringsAsFactors = FALSE)
ov <- ov[as.logical(ov$in_Ours), c("FlyBase_ID", "in_Fabian", "in_Carnes")]
genes$in_carnes <- as.integer(genes$primary_id %in% ov$FlyBase_ID[as.logical(ov$in_Carnes)])
genes$in_fabian <- as.integer(genes$primary_id %in% ov$FlyBase_ID[as.logical(ov$in_Fabian)])

# --- 4. Assemble and write ---------------------------------------------------
col_order <- c("gene_id", "symbol", "genename", "CHROM", "POS_min", "POS_max",
               "n_snps", "best_p", "sig_005", "sig_001", "sig_0001",
               "in_lifespan", "in_immune",
               "in_carnes", "in_fabian")
out <- genes[, col_order]

dir.create("results/supplementary_tables", showWarnings = FALSE, recursive = TRUE)
out_path <- "results/supplementary_tables/S3_candidate_genes.csv"
write.csv(out, out_path, row.names = FALSE)

message(sprintf("[14] Wrote %s (%d genes)", out_path, nrow(out)))
message(sprintf(
  "[14]  lifespan=%d immune=%d | carnes=%d fabian=%d",
  sum(out$in_lifespan), sum(out$in_immune),
  sum(out$in_carnes), sum(out$in_fabian)))
