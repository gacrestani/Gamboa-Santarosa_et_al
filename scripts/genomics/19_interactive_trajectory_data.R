#!/usr/bin/env Rscript
# 19_interactive_trajectory_data.R
# Purpose: Per-SNP allele-frequency data for the click-to-inspect panel of the
#          interactive Manhattan plots. Writes one JavaScript file that defines
#          window.SNP_TRAJ, keyed by "CHROM:POS"; detail.js draws from it.
# Inputs:  data/processed/processed_snps_treatments_scaled.rds  (01_prepare_snp_tables.R)
#          results/cmh/all_cmh.rds                              (03_cmh_tests.R)
#          results/permutations/permutation_{OvsO,OvsB}.tsv     (04_permutation_null.R)
# Outputs: results/interactive_manhattan/lib/traj/trajectories.js
#          results/interactive/snp_meta.rds  (gene per SNP, read by 20_interactive_manhattan.R)
# Run:     Rscript scripts/genomics/19_interactive_trajectory_data.R
#          (before 20_interactive_manhattan.R)
#
# The SNP set is the union of the three pages' clickable points, computed with
# the thresholds 20_interactive_manhattan.R uses.
#
# Trajectories are grouped by the four treatments (OBO, OB, nBO, nB; five
# replicates each): OBO and OB from generation 1 to 20, nBO and nB from
# generation 1 to 56.
#
# Per SNP: g = gene symbol(s) within +/-5 kb; oo/ob/bb = -log10(p) for O-vs-O,
# O-vs-B and B-vs-B; sig = comparisons in which the SNP is clickable;
# OBO/OB/nBO/nB = five [generation 1, final] frequency pairs each.

source("scripts/utils.R")

suppressPackageStartupMessages({
  library(jsonlite)
  library(TxDb.Dmelanogaster.UCSC.dm6.ensGene)
  library(GenomicRanges)
  library(org.Dm.eg.db)
  library(AnnotationDbi)
})

OUT_DIR   <- "results/interactive_manhattan/lib/traj"
ARMS      <- c("2L", "2R", "3L", "3R", "X")
BVB_HOVER <- 30           # B-vs-B hover bar on the -log10p scale (must match 20_interactive_manhattan.R)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# --- inputs -----------------------------------------------------------------
# Treatment-level table (OBO/OB/nBO/nB); row order matches all_cmh (both built
# from the same filtered_snps.txt), so union_rows indexes it identically.
snp_table <- readRDS("data/processed/processed_snps_treatments_scaled.rds")
all_cmh   <- readRDS("results/cmh/all_cmh.rds")
stopifnot(nrow(snp_table) == nrow(all_cmh),
          identical(as.character(snp_table$CHROM), as.character(all_cmh$CHROM)),
          identical(snp_table$POS, all_cmh$POS))

PERM <- list(
  OvsO = "results/permutations/permutation_OvsO.tsv",
  OvsB = "results/permutations/permutation_OvsB.tsv"
)
NL  <- function(p) -log10(p)
Thr <- function(key, a) as.numeric(quantile(ReadPermNull(PERM[[key]]), 1 - a, type = 1))
Sig <- function(p, t) { v <- NL(p); is.finite(v) & v >= t }

m_OvO <- Sig(all_cmh$o20_vs_o01, Thr("OvsO", 0.05))
m_OvB <- Sig(all_cmh$o20_vs_b56, Thr("OvsB", 0.05))
m_BvB <- Sig(all_cmh$b56_vs_b01, BVB_HOVER)
union_rows <- which(m_OvO | m_OvB | m_BvB)
message(sprintf("[19] union of clickable SNPs: %d", length(union_rows)))

# --- per-SNP gene symbols (+/-5 kb), one findOverlaps for the whole union ----
extended_genes <- local({
  g <- suppressMessages(genes(TxDb.Dmelanogaster.UCSC.dm6.ensGene))
  saved <- names(g); seqlevels(g) <- sub("^chr", "", seqlevels(g))
  ranges(g) <- IRanges(start = pmax(1, start(g) - 5000), end = end(g) + 5000)
  names(g) <- saved; g
})
SymbolsFor <- function(chrom, pos) {
  sym <- rep("", length(chrom))
  cand <- GRanges(chrom, IRanges(pos, pos))
  hits <- suppressWarnings(findOverlaps(cand, extended_genes))
  if (length(hits)) {
    hdf <- data.frame(q = queryHits(hits),
                      gid = names(extended_genes)[subjectHits(hits)],
                      stringsAsFactors = FALSE)
    smap <- suppressMessages(AnnotationDbi::mapIds(org.Dm.eg.db, unique(hdf$gid),
                                                   "SYMBOL", "FLYBASE"))
    hdf$s <- smap[hdf$gid]; hdf$s[is.na(hdf$s)] <- hdf$gid[is.na(hdf$s)]
    agg <- aggregate(s ~ q, hdf, function(x) paste(unique(x), collapse = " / "))
    sym[agg$q] <- agg$s
  }
  sym
}
TruncGenes <- function(s, k = 4) {
  vapply(strsplit(s, " / ", fixed = TRUE), function(g) {
    if (length(g) == 0 || (length(g) == 1 && g == "")) return("(intergenic)")
    if (length(g) > k) paste0(paste(g[seq_len(k)], collapse = " / "), " / +", length(g) - k)
    else paste(g, collapse = " / ")
  }, character(1))
}
SigTokens <- function(i) {
  toks <- c(if (m_OvO[i]) "OvO", if (m_OvB[i]) "OvB", if (m_BvB[i]) "BvB")
  paste(toks, collapse = ", ")
}

# --- frequency blocks for just the union rows -------------------------------
# Four treatments, 5 replicates each; selected end at gen20, controls at gen56.
RepCols <- function(kind, tr, gen)
  sprintf("%s_%s_rep%s_gen%s", kind, tr, sprintf("%02d", 1:5), gen)
freq_block <- function(tr, gen) {
  a <- as.matrix(snp_table[union_rows, RepCols("alt", tr, gen)])
  n <- as.matrix(snp_table[union_rows, RepCols("N",   tr, gen)])
  round(a / n, 4)
}
fOBO01 <- freq_block("OBO", "01"); fOBO20 <- freq_block("OBO", "20")
fOB01  <- freq_block("OB",  "01"); fOB20  <- freq_block("OB",  "20")
fnBO01 <- freq_block("nBO", "01"); fnBO56 <- freq_block("nBO", "56")
fnB01  <- freq_block("nB",  "01"); fnB56  <- freq_block("nB",  "56")

genes <- TruncGenes(SymbolsFor(all_cmh$CHROM[union_rows], all_cmh$POS[union_rows]))
# -log10(p) for each comparison, rounded to one decimal.
oo <- round(NL(all_cmh$o20_vs_o01[union_rows]), 1)   # O vs O
ob <- round(NL(all_cmh$o20_vs_b56[union_rows]), 1)   # O vs B
bb <- round(NL(all_cmh$b56_vs_b01[union_rows]), 1)   # B vs B
oo[!is.finite(oo)] <- NA; ob[!is.finite(ob)] <- NA; bb[!is.finite(bb)] <- NA
sig   <- vapply(union_rows, SigTokens, character(1))
keys  <- sprintf("%s:%s", all_cmh$CHROM[union_rows], all_cmh$POS[union_rows])

# a 5x2 frequency block -> list of 5 [gen1, final] pairs (NaN -> NA -> null)
Pairs <- function(m1, m2, k) {
  lapply(1:5, function(r) {
    v <- c(m1[k, r], m2[k, r]); v[!is.finite(v)] <- NA; unname(v)
  })
}

records <- lapply(seq_along(union_rows), function(k) {
  list(g   = genes[k],
       oo  = if (is.na(oo[k])) NULL else oo[k],
       ob  = if (is.na(ob[k])) NULL else ob[k],
       bb  = if (is.na(bb[k])) NULL else bb[k],
       sig = sig[k],
       OBO = Pairs(fOBO01, fOBO20, k),
       OB  = Pairs(fOB01,  fOB20,  k),
       nBO = Pairs(fnBO01, fnBO56, k),
       nB  = Pairs(fnB01,  fnB56,  k))
})
names(records) <- keys

json <- toJSON(records, auto_unbox = TRUE, na = "null", digits = 4)
out  <- file.path(OUT_DIR, "trajectories.js")
writeLines(paste0("window.SNP_TRAJ = ", json, ";"), out)

# gene map for the hover tooltips of 20_interactive_manhattan.R (key -> gene); union covers every hover point
dir.create("results/interactive", recursive = TRUE, showWarnings = FALSE)
saveRDS(data.frame(key = keys, gene = genes, stringsAsFactors = FALSE),
        "results/interactive/snp_meta.rds")

sz <- file.info(out)$size
message(sprintf("[19] wrote %d SNP records to %s (%.1f MB); gene map -> results/interactive/snp_meta.rds",
                length(records), out, sz / 1e6))
