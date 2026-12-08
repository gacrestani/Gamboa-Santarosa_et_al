#!/usr/bin/env Rscript
# 13_table_s2_candidate_snps.R
#
# Supplementary Table S2: annotated focal O-vs-O candidate SNPs. One row per SNP
# significant at the permutation FWER 0.05 threshold, with sig_001 / sig_0001
# indicator columns flagging the stricter thresholds -- one table, not one file
# per threshold (06_annotate_snps.R writes the per-threshold splits this reads).
#
# Inputs (results/significant_snps/, from 06_annotate_snps.R):
#   significant_snps_OvsO_005.tsv    (base, FWER 0.05)
#   significant_snps_OvsO_001.tsv    (FWER 0.01)
#   significant_snps_OvsO_0001.tsv   (FWER 0.001)
# Output:
#   results/supplementary_tables/S2_candidate_snps.csv
#
# Run after 06_annotate_snps.R, from the project root.

in_dir <- "results/significant_snps"
Read <- function(alpha)
  read.delim(file.path(in_dir, sprintf("significant_snps_OvsO_%s.tsv", alpha)),
             stringsAsFactors = FALSE)

base  <- Read("005")
s001  <- Read("001")
s0001 <- Read("0001")

key <- function(d) paste(d$CHROM, d$POS)
base$sig_001  <- as.integer(key(base) %in% key(s001))
base$sig_0001 <- as.integer(key(base) %in% key(s0001))

out <- base[order(base$CHROM, base$POS),
            c("CHROM", "POS", "pvalue", "sig_001", "sig_0001", "gene_ids", "symbols")]

dir.create("results/supplementary_tables", showWarnings = FALSE, recursive = TRUE)
out_path <- "results/supplementary_tables/S2_candidate_snps.csv"
write.csv(out, out_path, row.names = FALSE)
message(sprintf("[13] Wrote %s (%d SNPs; %d sig_001, %d sig_0001)",
                out_path, nrow(out), sum(out$sig_001), sum(out$sig_0001)))
