# 01_prepare_snp_tables.R
# Purpose: Build the SNP count tables used by every genomics script: keep the
#          major chromosome arms, filter on coverage (30 to 500 in every sample)
#          and pooled minor allele frequency (0.1%), add a cumulative position,
#          apply a generation-1 pseudocount and scale coverage to the pool size.
# Inputs:  data/filtered_snps.txt  (Dryad)
# Outputs: data/processed/processed_snps_{treatments,regimes}.rds
#          data/processed/processed_snps_{treatments,regimes}_scaled.rds
# Run:     Rscript scripts/genomics/01_prepare_snp_tables.R

source("scripts/utils.R")

library(data.table)
library(dplyr)

ReadSnpTable <-
  function(
    path = "data/filtered_snps.txt",
    mode = "treatments") {
    
    snp_table <- data.table::fread(file = path, header = TRUE)
    snp_table <- as.data.frame(snp_table)
    
    # "." marks a missing count; columns 6 onwards hold the counts.
    snp_table[snp_table == "."] <- 0
    snp_table[, 6:ncol(snp_table)] <- lapply(snp_table[, 6:ncol(snp_table)], as.numeric)
    
    # Sample naming:
    # default:    EBO, EB, CBO, CB (raw labels)
    # treatments: OBO, OB, nBO, nB (five replicates each)
    # regimes:    O_rep01-10, B_rep01-10
    
    if (mode == "regimes") {
      colnames <- colnames(snp_table)
      colnames <- gsub("CBO", "B", colnames(snp_table))
      colnames <- gsub("CB_rep01", "B_rep06", colnames)
      colnames <- gsub("CB_rep02", "B_rep07", colnames)
      colnames <- gsub("CB_rep03", "B_rep08", colnames)
      colnames <- gsub("CB_rep04", "B_rep09", colnames)
      colnames <- gsub("CB_rep05", "B_rep10", colnames)
      
      colnames <- gsub("EBO", "O", colnames)
      colnames <- gsub("EB_rep01", "O_rep06", colnames)
      colnames <- gsub("EB_rep02", "O_rep07", colnames)
      colnames <- gsub("EB_rep03", "O_rep08", colnames)
      colnames <- gsub("EB_rep04", "O_rep09", colnames)
      colnames <- gsub("EB_rep05", "O_rep10", colnames)
      
      colnames(snp_table) <- colnames
      
    } else if (mode == "treatments") {
      colnames <- colnames(snp_table)
      
      colnames <- gsub("EB", "OB", colnames)
      colnames <- gsub("CB", "nB", colnames)
      
      colnames(snp_table) <- colnames
    }
    
    return(snp_table)
  }

AddAbsPosToSnpTable <-
  function(
    snp_table) {
    
    # Drosophila chromosome size data from https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4352887/ (table 1)
    chromosome_sizes <- c("2L" = 23513712,
                          "2R" = 25286936,
                          "3L" = 28110227,
                          "3R" = 32079331,
                          "X" = 23542271) 
    
    snp_table <- snp_table %>%
      mutate(ABS_POS = case_when(CHROM == "2L" ~ POS,
                                 CHROM == "2R" ~ POS + sum(chromosome_sizes[1]),
                                 CHROM == "3L" ~ POS + sum(chromosome_sizes[1:2]),
                                 CHROM == "3R" ~ POS + sum(chromosome_sizes[1:3]),
                                 CHROM == "X" ~ POS  + sum(chromosome_sizes[1:4])))
    
    return(snp_table)
  }

FilterMAF <-
  function(
    snp_table,
    limit = 0.001) {

    # Computes one pooled alt-allele frequency per SNP (sum of alt counts
    # across samples / sum of coverages) and drops SNPs whose pooled
    # frequency falls outside [limit, 1 - limit].
    samples <- gsub("N_", "", colnames(snp_table)[grepl("^N_", colnames(snp_table))])
    alt_sums <- rowSums(snp_table[paste("alt_", samples, sep="")])
    total_sums <- rowSums(snp_table[paste("N_", samples, sep="")])
    freq_rowsums <- alt_sums / total_sums
    snp_table <- snp_table[freq_rowsums >= limit & freq_rowsums <= (1 - limit),]

    return(snp_table)
  }

FilterMinAndMaxCov <-
  function(
    snp_table,
    min_cov = 30,
    max_cov = 500) {
    
    snp_table <- snp_table %>%
      filter(if_all(starts_with("N_"), ~ . >= min_cov & . <= max_cov))
    
    return(snp_table)
  }

FilterChromosomes <-
  function(
    snp_table,
    chromosomes = c("2L", "2R", "3L", "3R", "X")) {
    
    snp_table <- snp_table[snp_table$CHROM %in% chromosomes, ]
    
    return(snp_table)
  }

ReadAndPrepare <-
  function(
    path = "data/filtered_snps.txt",
    mode = "treatments",
    limit = 0.001,
    min_cov = 30,
    max_cov = 500,
    chromosomes = c("2L", "2R", "3L", "3R", "X")) {

    ReportDrop <- function(label, before, after) {
      message(sprintf("[%s mode] %s: %d -> %d SNPs (dropped %d, %.2f%%)",
                      mode, label, before, after, before - after,
                      100 * (before - after) / max(before, 1)))
    }

    snp_table <- ReadSnpTable(path, mode)
    message(sprintf("[%s mode] loaded: %d SNPs", mode, nrow(snp_table)))

    snp_table <- AddAbsPosToSnpTable(snp_table)

    n_before <- nrow(snp_table)
    snp_table <- FilterMAF(snp_table, limit)
    ReportDrop(sprintf("FilterMAF (limit=%g)", limit), n_before, nrow(snp_table))

    n_before <- nrow(snp_table)
    snp_table <- FilterMinAndMaxCov(snp_table, min_cov, max_cov)
    ReportDrop(sprintf("FilterMinAndMaxCov (min=%d, max=%d)", min_cov, max_cov),
               n_before, nrow(snp_table))

    n_before <- nrow(snp_table)
    snp_table <- FilterChromosomes(snp_table, chromosomes)
    ReportDrop(sprintf("FilterChromosomes (%s)", paste(chromosomes, collapse = ",")),
               n_before, nrow(snp_table))

    return(snp_table)

  }

ScaleSnpTable <-
  function(snp_table) {

    alt_cols <- grep("^alt_", names(snp_table), value = TRUE)
    cov_cols <- grep("^N_", names(snp_table), value = TRUE)

    for (i in seq_along(alt_cols)) {
      snp_table[[alt_cols[i]]] <-
        snp_table[[alt_cols[i]]] * (POOL_SIZE / snp_table[[cov_cols[i]]])
    }

    snp_table[cov_cols] <- POOL_SIZE

    return(snp_table)
  }

BumpFounderZeros <-
  function(snp_table, gen = "01") {

    # Founder pseudocount: in every gen01 cell an allele observed at count 0 is
    # bumped to 1 -- alt 0 -> 1, and the reference-absent case (alt == N) ->
    # alt = N - 1 so the reference gets a single count. Applied to raw integer
    # counts before scaling, so the CMH test does not treat the starting
    # frequency as perfectly fixed. Later generations are left untouched. The
    # pseudocount is applied to all four output tables.
    alt_cols <- grep(sprintf("^alt_.*_gen%s$", gen), colnames(snp_table), value = TRUE)
    n_zero <- 0L
    n_fixed <- 0L
    for (a in alt_cols) {
      n   <- sub("^alt_", "N_", a)
      alt <- snp_table[[a]]
      cov <- snp_table[[n]]
      is_zero  <- alt == 0
      is_fixed <- alt == cov
      alt[is_zero]   <- 1
      alt[is_fixed]  <- cov[is_fixed] - 1
      snp_table[[a]] <- alt
      n_zero  <- n_zero  + sum(is_zero)
      n_fixed <- n_fixed + sum(is_fixed)
    }
    message(sprintf(
      "[BumpFounderZeros gen%s] bumped %d zero-count and %d fixed-count cells across %d founder columns",
      gen, n_zero, n_fixed, length(alt_cols)))

    return(snp_table)
  }


# Run the full preparation pipeline only when this file is executed directly
# (Rscript), not when it is sourced for its functions.
if (sys.nframe() == 0L) {

  dir.create("data/processed", showWarnings = FALSE)
  dir.create("results", showWarnings = FALSE)
  dir.create("results/figures", showWarnings = FALSE)


  snp_table_treatments <- ReadAndPrepare(mode = "treatments")
  snp_table_treatments <- BumpFounderZeros(snp_table_treatments)
  saveRDS(snp_table_treatments, "data/processed/processed_snps_treatments.rds")

  snp_table_regimes <- ReadAndPrepare(mode = "regimes")
  snp_table_regimes <- BumpFounderZeros(snp_table_regimes)
  saveRDS(snp_table_regimes, "data/processed/processed_snps_regimes.rds")

  # Coverage-scaled tables
  snp_table_treatments_scaled <- ScaleSnpTable(snp_table_treatments)
  saveRDS(snp_table_treatments_scaled, "data/processed/processed_snps_treatments_scaled.rds")

  snp_table_regimes_scaled <- ScaleSnpTable(snp_table_regimes)
  saveRDS(snp_table_regimes_scaled, "data/processed/processed_snps_regimes_scaled.rds")

}