#!/usr/bin/env Rscript
# 06_annotate_snps.R
#
# Annotate significant SNPs and aggregate them into per-gene tables at each
# permutation-based FWER threshold.
#
# For each (test x alpha) cell:
#   - Reads CMH p-values (03_cmh_tests.R) and the empirical max(-log10(p))
#     null distribution (04_permutation_null.R).
#   - Back-transforms the upper-tail quantile in -log10 space into a raw-p
#     threshold and selects SNPs that cross it.
#   - Annotates each surviving SNP with the gene(s) within +/-5 kb and their
#     FlyBase symbols.
#   - Writes results/significant_snps/significant_snps_<label>.tsv.
#
# For each test, a per-gene table is written to
# results/significant_genes/significant_genes_<test>.tsv with one row per gene
# hit by any SNP at the most-permissive threshold and 1/0 indicator columns
# (sig_005 / sig_001 / sig_0001) for stricter thresholds.
#
# Inputs:
#   data/processed/processed_snps_regimes_scaled.rds
#   results/cmh/all_cmh.rds
#   results/permutations/permutation_OvsO.tsv
#   results/permutations/permutation_BvsB.tsv
#   results/permutations/permutation_OvsB.tsv
#
# Run: Rscript scripts/genomics/06_annotate_snps.R

source("scripts/utils.R")

suppressPackageStartupMessages({
  library(TxDb.Dmelanogaster.UCSC.dm6.ensGene)
  library(GenomicRanges)
  library(org.Dm.eg.db)
  library(AnnotationDbi)
})

dir.create("results/significant_snps",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/significant_genes", recursive = TRUE, showWarnings = FALSE)

# --- 1. Inputs ---------------------------------------------------------------
snp_table_regimes_scaled <- readRDS("data/processed/processed_snps_regimes_scaled.rds")
all_cmh                  <- readRDS("results/cmh/all_cmh.rds")

# --- 2. Helpers --------------------------------------------------------------
# Compact scientific notation for p-values written to disk. formatC bypasses
# options(scipen) so we always get e-notation regardless of the global setting.
FormatScientific <- function(x, digits = 3) {
  out <- formatC(x, format = "e", digits = digits)
  out[is.na(x)] <- NA_character_
  out
}

# Gene ranges padded +/-window bp: the same window Gowinda uses in
# 07_go_enrichment.R (the two gene sets differ by one gene).
BuildExtendedGenes <- function(window = 5000) {
  g <- suppressMessages(genes(TxDb.Dmelanogaster.UCSC.dm6.ensGene))
  saved_names <- names(g)
  seqlevels(g) <- sub("^chr", "", seqlevels(g))
  ranges(g) <- IRanges(start = pmax(1, start(g) - window),
                       end   = end(g) + window)
  names(g) <- saved_names
  g
}
extended_genes <- BuildExtendedGenes(window = 5000)

# Per-SNP annotation: one row per candidate SNP with comma-collapsed gene IDs
# and SYMBOLs for the genes whose +/-5 kb window the SNP falls inside.
# Intergenic SNPs get empty gene_ids / symbols fields.
AnnotateCandidates <- function(sig_idx, pvals,
                               snp_table = snp_table_regimes_scaled,
                               gene_gr   = extended_genes) {
  if (length(sig_idx) == 0) {
    return(data.frame(
      CHROM    = character(0),
      POS      = integer(0),
      pvalue   = character(0),
      gene_ids = character(0),
      symbols  = character(0),
      stringsAsFactors = FALSE
    ))
  }

  out <- data.frame(
    CHROM    = snp_table$CHROM[sig_idx],
    POS      = snp_table$POS[sig_idx],
    pvalue   = FormatScientific(pvals[sig_idx]),
    gene_ids = "",
    symbols  = "",
    stringsAsFactors = FALSE
  )

  cand <- GRanges(
    seqnames = snp_table$CHROM[sig_idx],
    ranges   = IRanges(start = snp_table$POS[sig_idx],
                       end   = snp_table$POS[sig_idx])
  )
  hits <- suppressWarnings(findOverlaps(cand, gene_gr))
  if (length(hits) == 0) return(out)

  hit_df <- data.frame(
    snp_row = queryHits(hits),
    gene_id = names(gene_gr)[subjectHits(hits)],
    stringsAsFactors = FALSE
  )
  symbol_map <- suppressMessages(
    AnnotationDbi::mapIds(org.Dm.eg.db,
                          keys    = unique(hit_df$gene_id),
                          column  = "SYMBOL",
                          keytype = "FLYBASE")
  )
  hit_df$symbol <- symbol_map[hit_df$gene_id]
  hit_df$symbol[is.na(hit_df$symbol)] <- hit_df$gene_id[is.na(hit_df$symbol)]

  per_snp <- aggregate(cbind(gene_id, symbol) ~ snp_row, data = hit_df,
                       FUN = function(x) paste(unique(x), collapse = ","))
  out$gene_ids[per_snp$snp_row] <- per_snp$gene_id
  out$symbols[per_snp$snp_row]  <- per_snp$symbol
  out
}

# Per-test gene-level aggregation. Rows are genes hit (within +/-window) by at
# least one SNP at the most-permissive threshold; columns include indicator
# flags for stricter thresholds (sig_<alpha>).
SnpsToSignificantGenes <- function(pvals, thresholds, snp_table,
                                   gene_gr = extended_genes) {
  if (is.null(names(thresholds)) || anyNA(names(thresholds))) {
    stop("thresholds must be a named numeric vector")
  }
  g <- gene_gr

  base_alpha <- names(thresholds)[which.max(thresholds)]
  base_idx   <- which(is.finite(pvals) & pvals > 0 & pvals <= thresholds[[base_alpha]])

  empty <- function() {
    cols <- c("gene_id", "symbol", "CHROM", "POS_min", "POS_max",
              "n_snps", "best_p",
              paste0("sig_", names(thresholds)))
    out <- as.data.frame(matrix(nrow = 0, ncol = length(cols)))
    colnames(out) <- cols
    out
  }
  if (length(base_idx) == 0) return(empty())

  cand <- GRanges(
    seqnames = snp_table$CHROM[base_idx],
    ranges   = IRanges(start = snp_table$POS[base_idx],
                       end   = snp_table$POS[base_idx])
  )
  mcols(cand)$p <- pvals[base_idx]

  hits <- suppressWarnings(findOverlaps(cand, g))
  if (length(hits) == 0) return(empty())

  hit_df <- data.frame(
    gene_id = names(g)[subjectHits(hits)],
    CHROM   = as.character(seqnames(cand[queryHits(hits)])),
    POS     = start(cand[queryHits(hits)]),
    p       = mcols(cand[queryHits(hits)])$p,
    stringsAsFactors = FALSE
  )

  n_df    <- aggregate(POS ~ gene_id, data = hit_df, FUN = length)
  colnames(n_df)[2] <- "n_snps"
  min_df  <- aggregate(POS ~ gene_id, data = hit_df, FUN = min)
  colnames(min_df)[2] <- "POS_min"
  max_df  <- aggregate(POS ~ gene_id, data = hit_df, FUN = max)
  colnames(max_df)[2] <- "POS_max"
  best_df <- aggregate(p   ~ gene_id, data = hit_df, FUN = min)
  colnames(best_df)[2] <- "best_p"
  chrom_df <- aggregate(CHROM ~ gene_id, data = hit_df,
                        FUN = function(x) x[1])

  agg <- Reduce(function(a, b) merge(a, b, by = "gene_id"),
                list(chrom_df, min_df, max_df, n_df, best_df))

  agg$symbol <- suppressMessages(
    AnnotationDbi::mapIds(org.Dm.eg.db,
                          keys    = agg$gene_id,
                          column  = "SYMBOL",
                          keytype = "FLYBASE")
  )

  for (alpha in names(thresholds)) {
    sig_idx <- which(is.finite(pvals) & pvals > 0 & pvals <= thresholds[[alpha]])
    if (length(sig_idx) == 0) {
      agg[[paste0("sig_", alpha)]] <- 0L
      next
    }
    cand_a <- GRanges(
      seqnames = snp_table$CHROM[sig_idx],
      ranges   = IRanges(start = snp_table$POS[sig_idx],
                         end   = snp_table$POS[sig_idx])
    )
    hits_a <- suppressWarnings(findOverlaps(cand_a, g))
    hit_genes <- unique(names(g)[subjectHits(hits_a)])
    agg[[paste0("sig_", alpha)]] <- as.integer(agg$gene_id %in% hit_genes)
  }

  out <- agg[, c("gene_id", "symbol", "CHROM", "POS_min", "POS_max",
                 "n_snps", "best_p",
                 paste0("sig_", names(thresholds)))]
  out <- out[order(out$best_p), ]
  rownames(out) <- NULL
  out
}

# --- 3. Permutation thresholds -----------------------------------------------
# All three permutation files store max(-log10(p)) per iteration. Upper-tail
# quantile in -log10 space back-transforms into the lower-tail raw-p threshold
# at the corresponding alpha.
perm_OvsO <- read.table("results/permutations/permutation_OvsO.tsv",
                        header = TRUE, sep = "\t")
perm_BvsB <- read.table("results/permutations/permutation_BvsB.tsv",
                        header = TRUE, sep = "\t")
perm_OvsB <- read.table("results/permutations/permutation_OvsB.tsv",
                        header = TRUE, sep = "\t")

NegLog10QuantileToP <- function(x, probs) {
  out <- 10^(-as.numeric(quantile(x, probs = probs, type = 1)))
  names(out) <- c("0.10", "0.05", "0.01", "0.001")
  out
}
thresholds_OvsO <- NegLog10QuantileToP(perm_OvsO$max_neglog10p,
                                       c(0.90, 0.95, 0.99, 0.999))
thresholds_BvsB <- NegLog10QuantileToP(perm_BvsB$max_neglog10p,
                                       c(0.90, 0.95, 0.99, 0.999))
thresholds_OvsB <- NegLog10QuantileToP(perm_OvsB$max_neglog10p,
                                       c(0.90, 0.95, 0.99, 0.999))

# --- 4. Annotated SNP tables (one file per test x threshold) ----------------
# Label suffix is the alpha with the decimal stripped (010 / 005 / 001 / 0001),
# matching the Gowinda labels in 07_go_enrichment.R.
WriteAnnotatedSnps <- function(label_prefix, pvals, thresholds) {
  for (alpha in names(thresholds)) {
    label   <- sprintf("%s_%s", label_prefix, sub("0\\.", "0", alpha))
    sig_idx <- which(is.finite(pvals) & pvals > 0 & pvals <= thresholds[[alpha]])
    ann     <- AnnotateCandidates(sig_idx, pvals)
    out_path <- sprintf("results/significant_snps/significant_snps_%s.tsv", label)
    write.table(ann, out_path, sep = "\t",
                row.names = FALSE, col.names = TRUE, quote = FALSE)
    message(sprintf("[06] Wrote %s (%d SNPs)", out_path, nrow(ann)))
  }
}

WriteAnnotatedSnps("OvsO", all_cmh$o20_vs_o01, thresholds_OvsO)
WriteAnnotatedSnps("BvsB", all_cmh$b56_vs_b01, thresholds_BvsB)
WriteAnnotatedSnps("OvsB", all_cmh$o20_vs_b56, thresholds_OvsB)

# --- 5. Per-test significant-gene tables ------------------------------------
WriteSigGenes <- function(label, pvals, thresholds) {
  thr3 <- thresholds[c("0.05", "0.01", "0.001")]
  names(thr3) <- c("005", "001", "0001")

  out <- SnpsToSignificantGenes(pvals, thr3, snp_table_regimes_scaled)
  out$best_p <- FormatScientific(out$best_p)
  out_path <- sprintf("results/significant_genes/significant_genes_%s.tsv", label)
  write.table(out, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
  message(sprintf("[06] Wrote %s (%d genes)", out_path, nrow(out)))
  invisible(out)
}

WriteSigGenes("OvsO", all_cmh$o20_vs_o01, thresholds_OvsO)
WriteSigGenes("BvsB", all_cmh$b56_vs_b01, thresholds_BvsB)
WriteSigGenes("OvsB", all_cmh$o20_vs_b56, thresholds_OvsB)

# --- 6. Summary --------------------------------------------------------------
message("\n[06] Done.")
message("[06] Significant-SNP tables:")
for (f in list.files("results/significant_snps",
                     pattern = "^significant_snps_.*\\.tsv$",
                     full.names = TRUE)) {
  message(sprintf("  %s", f))
}
message("\n[06] Significant-gene tables:")
for (f in list.files("results/significant_genes",
                     pattern = "^significant_genes_.*\\.tsv$",
                     full.names = TRUE)) {
  message(sprintf("  %s", f))
}
