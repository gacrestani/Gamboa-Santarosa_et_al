#!/usr/bin/env Rscript
# 09_cross_study_convergence.R
#
# Two-level cross-study convergence: gene level vs pathway level. Tests whether
# the three studies share enriched GO terms and KEGG pathways above chance, and
# for shared terms measures how much their contributing genes overlap. A term
# shared by two studies whose contributing genes are largely disjoint is "same
# pathway, different genes".
#
# Reads the per-study enrichment tables written by 08_cross_study_enrichment.R
# (the FWER 0.05 run for this study) and the gene-overlap significance table.
#
# Inputs (results/cross_study_enrichment/):
#   our_KEGG_FWER005.tsv  fabian_KEGG.tsv  carnes_KEGG.tsv
#   our_GO_BP_FWER005.tsv fabian_GO_BP.tsv carnes_GO_BP.tsv
#   overlap_significance.tsv
# Outputs:
#   pathway_overlap_significance.tsv   shared_terms_genes.tsv
#
# Run: Rscript scripts/genomics/09_cross_study_convergence.R

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr)
  library(org.Dm.eg.db); library(AnnotationDbi)
})

in_dir  <- "results/cross_study_enrichment"
TAG     <- "FWER005"
studies <- c("This study", "Fabian", "Carnes")
ENR_P   <- 0.05   # nominal-p cutoff defining an "enriched" term (primary)

# --- helpers ----------------------------------------------------------------
PairTest <- function(a, b, N, level, criterion, comparison) {
  k1 <- length(a); k2 <- length(b); obs <- length(intersect(a, b))
  expd <- as.numeric(k1) * k2 / N
  data.frame(level = level, criterion = criterion, comparison = comparison,
             set1 = k1, set2 = k2, set3 = NA_integer_, universe = N,
             observed = obs, expected = round(expd, 2),
             fold = ifelse(expd > 0, round(obs / expd, 2), NA),
             p_value = phyper(obs - 1L, k1, N - k1, k2, lower.tail = FALSE),
             stringsAsFactors = FALSE)
}
ThreeTest <- function(a, b, c, N, level, criterion, B = 10000L) {
  set.seed(42L)
  k1 <- length(a); k2 <- length(b); k3 <- length(c)
  obs <- length(Reduce(intersect, list(a, b, c)))
  null <- vapply(seq_len(B), function(i)
    length(intersect(intersect(sample.int(N, k1), sample.int(N, k2)),
                     sample.int(N, k3))), integer(1))
  expd <- as.numeric(k1) * k2 * k3 / as.numeric(N)^2
  data.frame(level = level, criterion = criterion,
             comparison = "This study x Fabian x Carnes",
             set1 = k1, set2 = k2, set3 = k3, universe = N,
             observed = obs, expected = round(expd, 3),
             fold = ifelse(expd > 0, round(obs / expd, 2), NA),
             p_value = (sum(null >= obs) + 1L) / (B + 1L),
             stringsAsFactors = FALSE)
}
Jacc <- function(a, b) {
  u <- length(union(a, b)); if (u == 0) NA_real_ else length(intersect(a, b)) / u
}
GenesIn <- function(df, id) {
  r <- df[df$ID == id, ]
  if (nrow(r) == 0 || is.na(r$geneID[1])) character(0) else strsplit(r$geneID[1], "/")[[1]]
}

# --- load enrichment tables -------------------------------------------------
load_set <- function(kind) {
  paths <- c("This study" = file.path(in_dir, sprintf("our_%s_%s.tsv",
                                                      if (kind == "KEGG") "KEGG" else "GO_BP", TAG)),
             "Fabian" = file.path(in_dir, sprintf("fabian_%s.tsv",
                                                  if (kind == "KEGG") "KEGG" else "GO_BP")),
             "Carnes" = file.path(in_dir, sprintf("carnes_%s.tsv",
                                                  if (kind == "KEGG") "KEGG" else "GO_BP")))
  lapply(paths, function(p) suppressWarnings(read_tsv(p, show_col_types = FALSE)))
}
kegg <- load_set("KEGG")
go   <- load_set("GO")

# --- pathway-set overlap significance (KEGG + GO; nominal-p and FDR) --------
RunLevel <- function(elist, level) {
  N   <- length(unique(unlist(lapply(elist, function(d) d$ID))))
  acc <- list()
  for (crit in c("nominal_p<0.05", "FDR<0.05")) {
    col  <- if (crit == "nominal_p<0.05") "pvalue" else "p.adjust"
    sets <- lapply(elist, function(d)
      if (nrow(d)) d$ID[!is.na(d[[col]]) & d[[col]] < 0.05] else character(0))
    acc <- c(acc, list(
      PairTest(sets[["This study"]], sets[["Fabian"]], N, level, crit, "This study x Fabian"),
      PairTest(sets[["This study"]], sets[["Carnes"]], N, level, crit, "This study x Carnes"),
      PairTest(sets[["Fabian"]],     sets[["Carnes"]], N, level, crit, "Fabian x Carnes"),
      ThreeTest(sets[["This study"]], sets[["Fabian"]], sets[["Carnes"]], N, level, crit)))
  }
  do.call(rbind, acc)
}
path_sig <- rbind(RunLevel(kegg, "KEGG"), RunLevel(go, "GO_BP"))
path_sig <- path_sig[order(path_sig$level, path_sig$criterion), ]
write.table(path_sig, file.path(in_dir, "pathway_overlap_significance.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- within-term gene disjointness (KEGG + GO BP) ---------------------------
# For terms enriched (nominal p<0.05) in >=2 studies, list each study's
# contributing genes and their pairwise overlap. Low overlap within a shared
# term = "same process, different genes".
Sym <- function(entrez) {
  if (length(entrez) == 0) return(character(0))
  s <- suppressMessages(mapIds(org.Dm.eg.db, keys = entrez, column = "SYMBOL",
                               keytype = "ENTREZID", multiVals = "first"))
  ifelse(is.na(s), entrez, s)
}
WithinLevel <- function(elist, level, to_symbol) {
  enr        <- lapply(elist, function(d) d$ID[!is.na(d$pvalue) & d$pvalue < ENR_P])
  shared_ids <- names(which(table(unlist(enr)) >= 2))
  rows <- list()
  for (id in shared_ids) {
    desc  <- na.omit(unlist(lapply(elist, function(d) d$Description[d$ID == id])))[1]
    inset <- studies[vapply(studies, function(s) id %in% enr[[s]], logical(1))]
    g     <- lapply(studies, function(s) GenesIn(elist[[s]], id)); names(g) <- studies
    disp  <- function(x) paste(if (to_symbol) Sym(x) else x, collapse = ",")
    rows[[length(rows) + 1]] <- data.frame(
      level = level, pathway = desc, ID = id,
      enriched_in = paste(inset, collapse = "; "),
      n_This = length(g[["This study"]]), n_Fabian = length(g[["Fabian"]]),
      n_Carnes = length(g[["Carnes"]]),
      jac_This_Fabian   = round(Jacc(g[["This study"]], g[["Fabian"]]), 3),
      jac_This_Carnes   = round(Jacc(g[["This study"]], g[["Carnes"]]), 3),
      jac_Fabian_Carnes = round(Jacc(g[["Fabian"]],     g[["Carnes"]]), 3),
      genes_This = disp(g[["This study"]]), genes_Fabian = disp(g[["Fabian"]]),
      genes_Carnes = disp(g[["Carnes"]]), stringsAsFactors = FALSE)
  }
  if (length(rows)) do.call(rbind, rows) else data.frame()
}
shared_terms <- rbind(WithinLevel(kegg, "KEGG", TRUE),
                      WithinLevel(go,   "GO_BP", FALSE))
write.table(shared_terms, file.path(in_dir, "shared_terms_genes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- console summary: gene vs pathway convergence per pair (KEGG + GO side by side) -
ov <- read_tsv(file.path(in_dir, "overlap_significance.tsv"), show_col_types = FALSE) |>
  dplyr::mutate(comparison = gsub("Ours", "This study", comparison))
gene_fold <- ov |> dplyr::filter(threshold %in% c("FWER_0.05", "n/a"),
                          grepl(" x ", comparison), !grepl("x .* x ", comparison)) |>
  dplyr::distinct(comparison, .keep_all = TRUE) |>
  dplyr::select(comparison, gene_fold = fold_enrichment, gene_p = p_value)

fold_at <- function(lvl) path_sig |>
  dplyr::filter(level == lvl, criterion == "nominal_p<0.05", !grepl("x .* x ", comparison)) |>
  dplyr::select(comparison, fold, p_value)
kegg_fold <- fold_at("KEGG")  |> dplyr::rename(KEGG_fold = fold, KEGG_p = p_value)
go_fold   <- fold_at("GO_BP") |> dplyr::rename(GO_fold = fold, GO_p = p_value)

mean_jac_go <- function(cmp) {
  sg <- shared_terms[shared_terms$level == "GO_BP", ]
  if (nrow(sg) == 0) return(NA_real_)
  a <- gsub(" x .*", "", cmp); b <- sub(".* x ", "", cmp)
  col <- c("This study x Fabian" = "jac_This_Fabian",
           "This study x Carnes" = "jac_This_Carnes",
           "Fabian x Carnes" = "jac_Fabian_Carnes")[[cmp]]
  sub <- sg[grepl(a, sg$enriched_in, fixed = TRUE) &
            grepl(b, sg$enriched_in, fixed = TRUE), ]
  if (nrow(sub) == 0) NA_real_ else round(mean(sub[[col]], na.rm = TRUE), 3)
}

summary_tbl <- gene_fold |>
  dplyr::left_join(kegg_fold, by = "comparison") |>
  dplyr::left_join(go_fold, by = "comparison") |>
  dplyr::rowwise() |>
  dplyr::mutate(GO_within_term_gene_jaccard = mean_jac_go(comparison)) |>
  dplyr::ungroup()

cat("\n=== Gene vs pathway convergence (nominal p<0.05) ===\n")
print(as.data.frame(summary_tbl), row.names = FALSE)
cat("\nGO_within_term_gene_jaccard = mean gene overlap WITHIN GO terms the pair shares.\n",
    "Low value alongside a significant GO_fold => same process, different genes.\n", sep = "")
cat(sprintf("\nShared enriched terms (>=2 studies): KEGG %d, GO_BP %d (shared_terms_genes.tsv)\n",
            sum(shared_terms$level == "KEGG"), sum(shared_terms$level == "GO_BP")))

message("[09] Done. Wrote pathway_overlap_significance.tsv and shared_terms_genes.tsv")
