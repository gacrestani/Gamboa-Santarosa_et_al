#!/usr/bin/env Rscript
# 08_cross_study_enrichment.R
#
# Cross-study functional enrichment comparison. Runs gene-list-based GO (BP)
# and KEGG enrichment on the candidate gene set of this study and on the gene
# lists of Fabian et al. (2018) and Carnes et al. (2015), and tests the
# gene-level overlap among the three studies.
#
# Run twice, once per candidate set (KEGG needs an internet connection):
#   PRIMARY_SIG=sig_005 Rscript scripts/genomics/08_cross_study_enrichment.R
#   PRIMARY_SIG=sig_001 Rscript scripts/genomics/08_cross_study_enrichment.R
#
# Inputs:
#   results/significant_genes/significant_genes_OvsO.tsv          (06_annotate_snps.R)
#   data/external/flybase/fbgn_annotation_ID_fb_2026_01.tsv.gz      (FlyBase ID table)
#   data/external/fabian/evl389-sup-0002-tables1.xls                (Fabian SNPs+genes)
#   data/external/carnes/pone.0138569.s002.xlsx                     (Carnes SNPs+genes)
#   data/external/carnes/pone.0138569.s003.xlsx                     (Carnes pre-computed GO)
# Outputs (under results/cross_study_enrichment/):
#   our_GO_BP_<tag>.tsv           our_KEGG_<tag>.tsv      (<tag> = FWER005 or FWER001)
#   fabian_GO_BP.tsv              fabian_KEGG.tsv
#   carnes_GO_BP.tsv              carnes_KEGG.tsv
#   carnes_GO_BP_DAVID_S3.tsv     (the GO list published by Carnes et al.)
#   gene_overlap_three_way_<tag>.tsv   summary_top_terms_<tag>.tsv
#   overlap_significance.tsv      (all FWER levels, written on every run)

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Dm.eg.db)
  library(AnnotationDbi)
  library(readxl)
})

out_dir <- "results/cross_study_enrichment"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Primary candidate-set threshold driving our gene list, the three-way overlap
# file, and our GO/KEGG enrichment (and the per-threshold output names). The
# full sweep across all three FWER levels is always written to
# overlap_significance.tsv regardless. Override with PRIMARY_SIG=sig_005 etc.
PRIMARY_SIG <- Sys.getenv("PRIMARY_SIG", "sig_001")
sig_tag <- c(sig_005 = "FWER005", sig_001 = "FWER001",
             sig_0001 = "FWER0001")[PRIMARY_SIG]
if (is.na(sig_tag))
  stop("PRIMARY_SIG must be one of sig_005 / sig_001 / sig_0001 (got '",
       PRIMARY_SIG, "').")
message(sprintf("[08] Primary candidate-set threshold: %s (%s)",
                PRIMARY_SIG, sig_tag))

# --- 0. Helpers: ID harmonization and overlap significance ------------------

# FlyBase secondary -> primary FBgn map (from the fbgn_annotation_ID precomputed
# table). Older studies (Carnes 2015, Fabian 2018) report FBgn IDs that FlyBase
# has since merged into other primary IDs; this map recovers them. Downloaded
# from FlyBase precomputed files (s3ftp.flybase.org).
.fb_annot_path <- "data/external/flybase/fbgn_annotation_ID_fb_2026_01.tsv.gz"
FB_SECONDARY_MAP <- local({
  raw <- read.delim(.fb_annot_path, header = FALSE, comment.char = "#",
                    quote = "", stringsAsFactors = FALSE, fill = TRUE,
                    col.names = c("symbol", "org", "primary", "secondary",
                                  "annot", "sec_annot"))
  raw <- raw[grepl("^FBgn[0-9]+$", raw$primary) & nzchar(raw$secondary), ]
  sec <- strsplit(raw$secondary, ",")
  setNames(rep(raw$primary, lengths(sec)), unlist(sec))
})
message(sprintf("[08] FlyBase secondary->primary map: %d secondary IDs",
                length(FB_SECONDARY_MAP)))

# Normalize a set of FlyBase IDs into the current org.Dm.eg.db primary-ID space
# so IDs of different annotation vintages (ours = current; Carnes 2015, Fabian
# 2018 = older) are compared in one space. IDs already current are kept; the
# rest are looked up in the FlyBase secondary->primary map and recovered when
# the primary they merged into is in the universe. IDs that resolve to neither
# are reported as unmapped.
HarmonizeFB <- function(ids, universe, label) {
  ids     <- unique(ids[!is.na(ids) & nzchar(ids)])
  current <- ids[ids %in% universe]
  stale   <- setdiff(ids, current)

  recovered <- character(0)
  if (length(stale) > 0) {
    mapped    <- FB_SECONDARY_MAP[stale]
    recovered <- unique(mapped[!is.na(mapped) & mapped %in% universe])
  }

  out        <- unique(c(current, recovered))
  n_unmapped <- length(ids) - length(out)
  message(sprintf(
    "[08] Harmonize %-7s: %d in -> %d current + %d recovered = %d kept (%d unmapped, %.1f%%)",
    label, length(ids), length(current),
    length(setdiff(out, current)), length(out),
    n_unmapped, 100 * n_unmapped / max(1L, length(ids))))
  list(ids = out, n_in = length(ids), n_kept = length(out),
       n_unmapped = n_unmapped)
}

# Pairwise overlap with a hypergeometric tail test over universe size N.
PairOverlap <- function(a, b, N, comparison, threshold) {
  k1 <- length(a); k2 <- length(b); obs <- length(intersect(a, b))
  expd <- as.numeric(k1) * k2 / N
  data.frame(
    threshold = threshold, comparison = comparison,
    set1 = k1, set2 = k2, set3 = NA_integer_, universe = N,
    observed = obs, expected = round(expd, 2),
    fold_enrichment = round(obs / expd, 2),
    p_value = phyper(obs - 1L, k1, N - k1, k2, lower.tail = FALSE),
    method = "hypergeometric", stringsAsFactors = FALSE)
}

# Three-way overlap significance by Monte Carlo (no closed-form 3-set
# hypergeometric). Draws sets of the observed sizes from the universe.
ThreeWayMC <- function(a, b, c, N, comparison, threshold,
                       B = 10000L, seed = 42L) {
  set.seed(seed)
  k1 <- length(a); k2 <- length(b); k3 <- length(c)
  obs  <- length(Reduce(intersect, list(a, b, c)))
  null <- vapply(seq_len(B), function(i)
    length(intersect(intersect(sample.int(N, k1), sample.int(N, k2)),
                     sample.int(N, k3))), integer(1))
  expd <- as.numeric(k1) * k2 * k3 / as.numeric(N)^2
  data.frame(
    threshold = threshold, comparison = comparison,
    set1 = k1, set2 = k2, set3 = k3, universe = N,
    observed = obs, expected = round(expd, 3),
    fold_enrichment = round(obs / max(expd, 1e-9), 2),
    p_value = (sum(null >= obs) + 1L) / (B + 1L),
    method = sprintf("monte_carlo_B%d", B), stringsAsFactors = FALSE)
}

# --- 1. Our gene list -------------------------------------------------------
our_genes <- read.table("results/significant_genes/significant_genes_OvsO.tsv",
                        header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                        quote = "", comment.char = "")
# Universe: all FlyBase IDs annotated in org.Dm.eg.db (proxy for the D. melanogaster genome).
universe_fb <- unique(keys(org.Dm.eg.db, keytype = "FLYBASE"))
N_universe  <- length(universe_fb)
message(sprintf("[08] Universe size: %d FlyBase IDs", N_universe))

our_fb <- HarmonizeFB(unique(our_genes$gene_id[our_genes[[PRIMARY_SIG]] == 1]),
                      universe_fb, "Ours")$ids
message(sprintf("[08] Ours (%s): %d unique FlyBase IDs", sig_tag, length(our_fb)))

# --- 2. Fabian gene list ----------------------------------------------------
fab_path <- "data/external/fabian/evl389-sup-0002-tables1.xls"
# The "candidate SNPs" sheet has two header rows; first column is FlyBase ID
# starting at row 4 of the underlying spreadsheet (skip = 3 here).
fab_raw <- suppressMessages(
  read_excel(fab_path, sheet = "candidate SNPs", skip = 3, col_names = FALSE))
fab_fb <- HarmonizeFB(grep("^FBgn[0-9]+$", fab_raw[[1]], value = TRUE),
                      universe_fb, "Fabian")$ids
message(sprintf("[08] Fabian: %d unique FlyBase IDs", length(fab_fb)))

# --- 3. Carnes gene list (from S002 SNP table) ------------------------------
# Each SNP row has up to three flanking gene FlyBase IDs ("Gene 1/2/3 FlyBase ID").
# We union across all three columns and de-duplicate.
carnes_snp_path <- "data/external/carnes/pone.0138569.s002.xlsx"
carnes_raw <- suppressMessages(read_excel(carnes_snp_path))
carnes_all <- unique(c(carnes_raw[["Gene 1 FlyBase ID"]],
                       carnes_raw[["Gene 2 FlyBase ID"]],
                       carnes_raw[["Gene 3 FlyBase ID"]]))
carnes_fb <- HarmonizeFB(carnes_all[grepl("^FBgn[0-9]+$", carnes_all)],
                         universe_fb, "Carnes")$ids
message(sprintf("[08] Carnes: %d unique FlyBase IDs from %d SNPs",
                length(carnes_fb), nrow(carnes_raw)))

# --- 4. Enrichment helpers --------------------------------------------------
RunGO_BP <- function(gene_fb, universe_fb, label) {
  ego <- enrichGO(gene          = gene_fb,
                  universe      = universe_fb,
                  OrgDb         = org.Dm.eg.db,
                  keyType       = "FLYBASE",
                  ont           = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 1,
                  qvalueCutoff  = 1,
                  readable      = TRUE)
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    message(sprintf("[08] %s GO BP: no terms returned", label))
    return(data.frame())
  }
  df <- as.data.frame(ego)
  message(sprintf("[08] %s GO BP: %d terms; %d FDR<0.05",
                  label, nrow(df), sum(df$p.adjust < 0.05, na.rm = TRUE)))
  df
}

RunKEGG <- function(gene_fb, universe_fb, label) {
  # Map FlyBase -> Entrez for KEGG.
  to_entrez <- function(x) {
    e <- suppressMessages(
      AnnotationDbi::mapIds(org.Dm.eg.db, keys = x,
                            column = "ENTREZID", keytype = "FLYBASE",
                            multiVals = "first"))
    unique(e[!is.na(e)])
  }
  g_ez <- to_entrez(gene_fb)
  u_ez <- to_entrez(universe_fb)
  message(sprintf("[08] %s KEGG: %d genes -> %d Entrez", label,
                  length(gene_fb), length(g_ez)))
  ek <- tryCatch(
    enrichKEGG(gene          = g_ez,
               universe      = u_ez,
               organism      = "dme",
               keyType       = "ncbi-geneid",
               pAdjustMethod = "BH",
               pvalueCutoff  = 1,
               qvalueCutoff  = 1),
    error = function(e) { message("KEGG failed: ", conditionMessage(e)); NULL }
  )
  if (is.null(ek) || nrow(as.data.frame(ek)) == 0) {
    message(sprintf("[08] %s KEGG: no terms returned", label))
    return(data.frame())
  }
  df <- as.data.frame(ek)
  message(sprintf("[08] %s KEGG: %d pathways; %d FDR<0.05",
                  label, nrow(df), sum(df$p.adjust < 0.05, na.rm = TRUE)))
  df
}

# --- 5. Run enrichments -----------------------------------------------------
our_go       <- RunGO_BP(our_fb,    universe_fb, "Ours")
fab_go       <- RunGO_BP(fab_fb,    universe_fb, "Fabian")
carnes_go    <- RunGO_BP(carnes_fb, universe_fb, "Carnes")
our_kegg     <- RunKEGG(our_fb,     universe_fb, "Ours")
fab_kegg     <- RunKEGG(fab_fb,     universe_fb, "Fabian")
carnes_kegg  <- RunKEGG(carnes_fb,  universe_fb, "Carnes")

write.table(our_go,      file.path(out_dir, sprintf("our_GO_BP_%s.tsv", sig_tag)),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(fab_go,      file.path(out_dir, "fabian_GO_BP.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(carnes_go,   file.path(out_dir, "carnes_GO_BP.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(our_kegg,    file.path(out_dir, sprintf("our_KEGG_%s.tsv", sig_tag)),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(fab_kegg,    file.path(out_dir, "fabian_KEGG.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(carnes_kegg, file.path(out_dir, "carnes_KEGG.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- 6. GO list published by Carnes et al. (their Table S3) ----------------
carnes_s3_path <- "data/external/carnes/pone.0138569.s003.xlsx"
carnes_s3 <- suppressMessages(read_excel(carnes_s3_path, sheet = 1))
names(carnes_s3)[1] <- "Description"
names(carnes_s3)[2:4] <- c("Count", "pvalue", "p.adjust")
carnes_s3$Description <- tolower(carnes_s3$Description)
write.table(carnes_s3, file.path(out_dir, "carnes_GO_BP_DAVID_S3.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
message(sprintf("[08] Carnes S3 (DAVID): %d terms; %d FDR<0.05",
                nrow(carnes_s3),
                sum(carnes_s3$p.adjust < 0.05, na.rm = TRUE)))

# --- 7. Three-way gene-level overlap ----------------------------------------
gene_sets <- list(Ours = our_fb, Fabian = fab_fb, Carnes = carnes_fb)
all_genes <- unique(unlist(gene_sets))
overlap_df <- data.frame(
  FlyBase_ID = all_genes,
  in_Ours    = all_genes %in% gene_sets$Ours,
  in_Fabian  = all_genes %in% gene_sets$Fabian,
  in_Carnes  = all_genes %in% gene_sets$Carnes,
  stringsAsFactors = FALSE
)
overlap_df$n_studies <- with(overlap_df,
                             as.integer(in_Ours) + as.integer(in_Fabian) +
                             as.integer(in_Carnes))
overlap_df$symbol <- suppressMessages(
  AnnotationDbi::mapIds(org.Dm.eg.db, keys = overlap_df$FlyBase_ID,
                        column = "SYMBOL", keytype = "FLYBASE",
                        multiVals = "first"))
overlap_df <- overlap_df[order(-overlap_df$n_studies, overlap_df$FlyBase_ID),
                         c("FlyBase_ID", "symbol",
                           "in_Ours", "in_Fabian", "in_Carnes", "n_studies")]
write.table(overlap_df, file.path(out_dir, sprintf("gene_overlap_three_way_%s.tsv", sig_tag)),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Pairwise + three-way overlap summary
pair_summary <- list(
  "Ours x Fabian"        = length(intersect(our_fb, fab_fb)),
  "Ours x Carnes"        = length(intersect(our_fb, carnes_fb)),
  "Fabian x Carnes"      = length(intersect(fab_fb, carnes_fb)),
  "Ours x Fabian x Carnes" = length(Reduce(intersect, gene_sets))
)
cat("\n[08] Gene-level overlaps:\n")
for (k in names(pair_summary)) {
  cat(sprintf("  %-25s : %d\n", k, pair_summary[[k]]))
}
cat(sprintf("\n  Ours = %d, Fabian = %d, Carnes = %d, Union = %d\n",
            length(our_fb), length(fab_fb), length(carnes_fb), length(all_genes)))

# --- 8. Overlap significance + threshold sensitivity ------------------------
# Raw intersection counts are confounded by set size, so test each overlap
# against chance given the set sizes and the common universe. Our candidate set
# is swept across the three permutation FWER thresholds (06's sig_* columns) to
# show the overlap conclusions are robust to the cutoff. Fabian and Carnes sets
# are fixed (already harmonized above).
thr_cols <- c("FWER_0.05" = "sig_005", "FWER_0.01" = "sig_001",
              "FWER_0.001" = "sig_0001")

sig_rows <- list()
for (tl in names(thr_cols)) {
  our_t <- HarmonizeFB(unique(our_genes$gene_id[our_genes[[thr_cols[[tl]]]] == 1]),
                       universe_fb, paste0("Ours/", tl))$ids
  sig_rows[[length(sig_rows) + 1]] <-
    PairOverlap(our_t, fab_fb,    N_universe, "Ours x Fabian",          tl)
  sig_rows[[length(sig_rows) + 1]] <-
    PairOverlap(our_t, carnes_fb, N_universe, "Ours x Carnes",          tl)
  sig_rows[[length(sig_rows) + 1]] <-
    ThreeWayMC(our_t, fab_fb, carnes_fb, N_universe,
               "Ours x Fabian x Carnes", tl)
}
# Fabian x Carnes is threshold-independent; reported once.
sig_rows[[length(sig_rows) + 1]] <-
  PairOverlap(fab_fb, carnes_fb, N_universe, "Fabian x Carnes", "n/a")

overlap_sig <- do.call(rbind, sig_rows)
write.table(overlap_sig, file.path(out_dir, "overlap_significance.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\n[08] Overlap significance (universe N =", N_universe, "):\n")
print(overlap_sig, row.names = FALSE)

# --- 9. Summary: top BP terms per study with overlap flag -------------------
top_n <- 25
make_top <- function(df, n) {
  if (nrow(df) == 0) return(character(0))
  d <- df[order(df$p.adjust, df$pvalue), ]
  tolower(head(d$Description, n))
}
our_top    <- make_top(our_go, top_n)
fab_top    <- make_top(fab_go, top_n)
carnes_top <- make_top(carnes_go, top_n)

all_terms <- unique(c(our_top, fab_top, carnes_top))
summary_df <- data.frame(
  Description = all_terms,
  in_ours     = all_terms %in% our_top,
  in_fabian   = all_terms %in% fab_top,
  in_carnes   = all_terms %in% carnes_top,
  stringsAsFactors = FALSE
)
summary_df$shared <- with(summary_df, in_ours + in_fabian + in_carnes)
summary_df <- summary_df[order(-summary_df$shared, summary_df$Description), ]
write.table(summary_df, file.path(out_dir, sprintf("summary_top_terms_%s.tsv", sig_tag)),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\n[08] Top-", top_n, " BP term presence across studies:\n", sep = "")
print(summary_df, row.names = FALSE)

cat("\n[08] Pairwise overlap counts (top", top_n, "BP terms):\n")
cat(sprintf("  Ours x Fabian : %d shared (of %d / %d)\n",
            sum(summary_df$in_ours & summary_df$in_fabian),
            sum(summary_df$in_ours), sum(summary_df$in_fabian)))
cat(sprintf("  Ours x Carnes : %d shared (of %d / %d)\n",
            sum(summary_df$in_ours & summary_df$in_carnes),
            sum(summary_df$in_ours), sum(summary_df$in_carnes)))
cat(sprintf("  Fabian x Carnes: %d shared (of %d / %d)\n",
            sum(summary_df$in_fabian & summary_df$in_carnes),
            sum(summary_df$in_fabian), sum(summary_df$in_carnes)))

message("\n[08] Done. Outputs in ", out_dir)
