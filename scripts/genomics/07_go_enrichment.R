#!/usr/bin/env Rscript
# 07_go_enrichment.R
#
# Gowinda-based GO enrichment for the significant-SNP sets produced by
# 06_annotate_snps.R. Per (test x alpha) cell:
#   - Reads results/significant_snps/significant_snps_<label>.tsv
#   - Writes the Gowinda candidate-snp-file (CHROM POS only, no header) to
#     data/processed/gowinda/candidates/candidate_<label>.tsv
#   - Runs Gowinda and writes results/gowinda/gowinda_<label>.tsv
#
# Gowinda outputs are cached: a run is skipped if its output already exists, so
# delete results/gowinda/ to recompute. Gowinda p-values come from unseeded
# simulations and vary slightly between runs.
#
# Inputs:
#   data/processed/processed_snps_regimes_scaled.rds   (background SNP universe)
#   results/significant_snps/significant_snps_*.tsv    (06_annotate_snps.R)
#   tools/Gowinda-1.12.jar                             (download separately; needs Java)
#
# Run: Rscript scripts/genomics/07_go_enrichment.R

source("scripts/utils.R")

suppressPackageStartupMessages({
  library(TxDb.Dmelanogaster.UCSC.dm6.ensGene)
  library(GenomicFeatures)
  library(org.Dm.eg.db)
  library(GO.db)
  library(AnnotationDbi)
})

dir.create("data/processed/gowinda/candidates", recursive = TRUE, showWarnings = FALSE)
dir.create("results/gowinda",                   recursive = TRUE, showWarnings = FALSE)

# --- 1. Inputs ---------------------------------------------------------------
snp_table_regimes_scaled <- readRDS("data/processed/processed_snps_regimes_scaled.rds")

# --- 2. Build Gowinda shared inputs ------------------------------------------
# All Gowinda inputs live under data/processed/gowinda/ in the exact format
# Gowinda expects (tab-separated, no header). GTF and gene-set files are
# cached because they depend only on Bioconductor packages and are slow to
# build; all_snps.tsv is always regenerated to stay in sync with the SNP
# filtering 01_prepare_snp_tables.R produced this run.
gtf_path     <- "data/processed/gowinda/dm6_exons.gtf"
geneset_path <- "data/processed/gowinda/go_genesets.tsv"
allsnp_path  <- "data/processed/gowinda/all_snps.tsv"

if (!file.exists(gtf_path)) {
  message("[07] Building ", gtf_path)
  ex_by_gene <- exonsBy(TxDb.Dmelanogaster.UCSC.dm6.ensGene, by = "gene")
  ex_unlist  <- unlist(ex_by_gene)
  gene_ids   <- rep(names(ex_by_gene), lengths(ex_by_gene))
  gtf_df <- data.frame(
    chr        = sub("^chr", "", as.character(seqnames(ex_unlist))),
    source     = "TxDb",
    feature    = "exon",
    start      = start(ex_unlist),
    end        = end(ex_unlist),
    score      = ".",
    strand     = as.character(strand(ex_unlist)),
    frame      = ".",
    attributes = sprintf('gene_id "%s";', gene_ids),
    stringsAsFactors = FALSE
  )
  write.table(gtf_df, gtf_path, sep = "\t",
              row.names = FALSE, col.names = FALSE, quote = FALSE)
}

if (!file.exists(geneset_path)) {
  message("[07] Building ", geneset_path)
  all_fb   <- keys(org.Dm.eg.db, keytype = "FLYBASE")
  go_annot <- AnnotationDbi::select(org.Dm.eg.db,
                                    keys     = all_fb,
                                    columns  = c("GO", "EVIDENCE", "ONTOLOGY"),
                                    keytype  = "FLYBASE")
  unwanted <- c("TAS", "NAS", "IC", "ND")
  go_annot <- go_annot[!is.na(go_annot$GO) & !go_annot$EVIDENCE %in% unwanted, ]
  by_go <- lapply(split(go_annot$FLYBASE, go_annot$GO), unique)
  terms <- AnnotationDbi::select(GO.db, keys = names(by_go),
                                 columns = "TERM", keytype = "GOID")
  desc  <- setNames(terms$TERM, terms$GOID)
  out_df <- data.frame(
    go_id = names(by_go),
    desc  = desc[names(by_go)],
    genes = vapply(by_go, paste, FUN.VALUE = character(1), collapse = " "),
    stringsAsFactors = FALSE
  )
  out_df <- out_df[!is.na(out_df$desc) & out_df$desc != "", ]
  write.table(out_df, geneset_path, sep = "\t",
              row.names = FALSE, col.names = FALSE, quote = FALSE)
}

message("[07] Writing ", allsnp_path)
write.table(snp_table_regimes_scaled[, c("CHROM", "POS")],
            allsnp_path, sep = "\t",
            row.names = FALSE, col.names = FALSE, quote = FALSE)

# --- 3. Build per-label Gowinda candidate-snp-file inputs ----------------
sig_snp_files <- list.files("results/significant_snps",
                            pattern = "^significant_snps_(.*)\\.tsv$",
                            full.names = TRUE)
if (length(sig_snp_files) == 0) {
  stop("No significant-SNP files in results/significant_snps/. ",
       "Run scripts/genomics/06_annotate_snps.R first.")
}
labels <- sub("^significant_snps_(.*)\\.tsv$", "\\1", basename(sig_snp_files))

for (i in seq_along(sig_snp_files)) {
  snps <- read.table(sig_snp_files[i], header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, quote = "", comment.char = "")
  cand_path <- sprintf("data/processed/gowinda/candidates/candidate_%s.tsv", labels[i])
  write.table(snps[, c("CHROM", "POS")],
              cand_path, sep = "\t",
              row.names = FALSE, col.names = FALSE, quote = FALSE)
}

# --- 4. Gowinda helpers ------------------------------------------------------
GOWINDA_COLS <- c("ID", "sim_avg_genes", "Count",
                  "pvalue", "p.adjust",
                  "n_cand_genes_w_snp",
                  "n_geneset_genes_w_snp",
                  "n_geneset_total",
                  "Description", "gene_ids")

# Gowinda writes headerless TSV. Prepend the column header if missing so the
# files are self-describing. Idempotent.
EnsureGowindaHeader <- function(path, cols = GOWINDA_COLS) {
  header_line <- paste(cols, collapse = "\t")
  if (file.info(path)$size == 0) {
    writeLines(header_line, path)
    return(invisible())
  }
  first <- readLines(path, n = 1L)
  if (identical(first, header_line)) return(invisible())
  body <- readLines(path)
  writeLines(c(header_line, body), path)
  invisible()
}

RunGowinda <- function(label,
                       window = 5000,
                       n_sims = 100000) {
  cand_path <- sprintf("data/processed/gowinda/candidates/candidate_%s.tsv", label)
  out_path  <- sprintf("results/gowinda/gowinda_%s.tsv", label)

  if (!file.exists(cand_path)) {
    stop(sprintf("Missing Gowinda candidate input %s.", cand_path))
  }

  if (!file.exists(out_path)) {
    n_cand <- as.integer(strsplit(system(sprintf("wc -l < %s", shQuote(cand_path)),
                                         intern = TRUE), "\\s+")[[1]][1])
    cmd <- sprintf(
      paste("java -jar tools/Gowinda-1.12.jar",
            "--snp-file %s",
            "--candidate-snp-file %s",
            "--gene-set-file %s",
            "--annotation-file %s",
            "--simulations %d",
            "--gene-definition updownstream%d",
            "--mode gene",
            "--threads %d",
            "--min-significance 1",
            "--output-file %s"),
      allsnp_path, cand_path, geneset_path, gtf_path,
      n_sims, window,
      max(1, parallel::detectCores(logical = TRUE) - 1),
      out_path
    )
    message(sprintf("[07] Running Gowinda for %s (%d candidate SNPs)",
                    label, n_cand))
    # Gowinda exits with code 1 even on success; verify by checking the file.
    system(cmd)
    if (!file.exists(out_path)) {
      stop(sprintf("Gowinda failed for %s (no output file written)", label))
    }
  }

  EnsureGowindaHeader(out_path)
}

# --- 5. Run Gowinda for each label ------------------------------------------
for (label in labels) {
  RunGowinda(label)
}

# --- 6. Summary -------------------------------------------------------------
message("\n[07] Done. Gowinda outputs:")
for (f in list.files("results/gowinda", pattern = "^gowinda_.*\\.tsv$",
                     full.names = TRUE)) {
  message(sprintf("  %s", f))
}
