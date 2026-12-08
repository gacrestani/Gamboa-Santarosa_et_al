# 03_cmh_tests.R
# Purpose: Cochran-Mantel-Haenszel test per SNP for the nine comparisons shown in
#          Figure 4 and Supplementary Figures 8 and 9.
# Inputs:  data/processed/processed_snps_{treatments,regimes}_scaled.rds  (01_prepare_snp_tables.R)
# Outputs: results/cmh/all_cmh.rds  (one p-value column per comparison)
# Run:     Rscript scripts/genomics/03_cmh_tests.R

source("scripts/utils.R")

library(parallel)

CmhTest <- function(snp_table,
                    treatment1,
                    gen1,
                    treatment2,
                    gen2) {
  snp_table_filtered <- FilterSamples(
    snp_table = snp_table,
    treatment1 = treatment1,
    gen1 = gen1,
    treatment2 = treatment2,
    gen2 = gen2
  )

  replicates <- CountReplicates(snp_table_filtered)
  n_reps <- length(replicates)

  alt1_cols <- paste0("alt_", treatment1, "_rep", replicates, "_gen", gen1)
  alt2_cols <- paste0("alt_", treatment2, "_rep", replicates, "_gen", gen2)
  n1_cols   <- paste0("N_", treatment1, "_rep", replicates, "_gen", gen1)
  n2_cols   <- paste0("N_", treatment2, "_rep", replicates, "_gen", gen2)

  alt1 <- as.matrix(snp_table_filtered[, alt1_cols])
  alt2 <- as.matrix(snp_table_filtered[, alt2_cols])
  n1   <- as.matrix(snp_table_filtered[, n1_cols])
  n2   <- as.matrix(snp_table_filtered[, n2_cols])

  num_cores <- max(1, parallel::detectCores(logical = TRUE) - 1)

  p_values <- parallel::mclapply(seq_len(nrow(snp_table_filtered)), function(i) {
    vals <- rbind(alt1[i, ], alt2[i, ], n1[i, ], n2[i, ])

    if (anyNA(vals))
      return(1)  # no information in any stratum

    # Build the 2 x 2 x K array: rbind interleaves the four cells per replicate
    # so that array() fills one stratum per slice.
    mat <- rbind(vals[1, ],
                 vals[3, ] - vals[1, ],
                 vals[2, ],
                 vals[4, ] - vals[2, ])
    a <- array(mat, dim = c(2, 2, n_reps))

    out <- tryCatch(
      stats::mantelhaen.test(a)$p.value,
      error = function(e)
        1
    )
    if (is.nan(out))
      out <- 1
    out
  }, mc.cores = num_cores)

  p <- unlist(p_values)
  return(p)

}

# The tests below are skipped when CMH_FUNCTIONS_ONLY=TRUE, so that
# 04_permutation_null.R can source this file for CmhTest() alone.
if (isTRUE(as.logical(Sys.getenv("CMH_FUNCTIONS_ONLY", "FALSE")))) {
  cat("[03_cmh_tests.R] CMH_FUNCTIONS_ONLY set, skipping driver block.\n")
} else {

snp_table_treatments_scaled <-
  readRDS("data/processed/processed_snps_treatments_scaled.rds")

snp_table_regimes_scaled <-
  readRDS("data/processed/processed_snps_regimes_scaled.rds")

# Within-treatment O-regime time series (Figure 4).
o20_vs_o01 <- CmhTest(
  snp_table = snp_table_regimes_scaled,
  treatment1 = "O",
  gen1 = "01",
  treatment2 = "O",
  gen2 = "20"
)

obo20_vs_obo01 <- CmhTest(
  snp_table = snp_table_treatments_scaled,
  treatment1 = "OBO",
  gen1 = "01",
  treatment2 = "OBO",
  gen2 = "20"
)

ob20_vs_ob01 <- CmhTest(
  snp_table = snp_table_treatments_scaled,
  treatment1 = "OB",
  gen1 = "01",
  treatment2 = "OB",
  gen2 = "20"
)

# O vs B late generation
o20_vs_b56 <- CmhTest(
  snp_table = snp_table_regimes_scaled,
  treatment1 = "O",
  gen1 = "20",
  treatment2 = "B",
  gen2 = "56"
)

obo20_vs_nbo56 <- CmhTest(
  snp_table = snp_table_treatments_scaled,
  treatment1 = "OBO",
  gen1 = "20",
  treatment2 = "nBO",
  gen2 = "56"
)

ob20_vs_nb56 <- CmhTest(
  snp_table = snp_table_treatments_scaled,
  treatment1 = "OB",
  gen1 = "20",
  treatment2 = "nB",
  gen2 = "56"
)

# Within-treatment B-regime time series (Supplementary Figure 8).
b56_vs_b01 <- CmhTest(
  snp_table = snp_table_regimes_scaled,
  treatment1 = "B",
  gen1 = "01",
  treatment2 = "B",
  gen2 = "56"
)

nbo56_vs_nbo01 <- CmhTest(
  snp_table = snp_table_treatments_scaled,
  treatment1 = "nBO",
  gen1 = "01",
  treatment2 = "nBO",
  gen2 = "56"
)

nb56_vs_nb01 <- CmhTest(
  snp_table = snp_table_treatments_scaled,
  treatment1 = "nB",
  gen1 = "01",
  treatment2 = "nB",
  gen2 = "56"
)

cmh_pvals <- data.frame(
  o20_vs_o01     = o20_vs_o01,
  obo20_vs_obo01 = obo20_vs_obo01,
  ob20_vs_ob01   = ob20_vs_ob01,
  o20_vs_b56     = o20_vs_b56,
  obo20_vs_nbo56 = obo20_vs_nbo56,
  ob20_vs_nb56   = ob20_vs_nb56,
  b56_vs_b01     = b56_vs_b01,
  nbo56_vs_nbo01 = nbo56_vs_nbo01,
  nb56_vs_nb01   = nb56_vs_nb01
)


fdr_cmh <- as.data.frame(lapply(cmh_pvals, function(p) p.adjust(p, method = "fdr")))
names(fdr_cmh) <- paste0(names(fdr_cmh), "_fdr")

all_cmh <- cbind(
  snp_table_treatments_scaled[c("CHROM", "POS", "REF", "ALT", "ABS_POS")],
  cmh_pvals,
  fdr_cmh)

dir.create("results/cmh", recursive = TRUE, showWarnings = FALSE)
saveRDS(all_cmh, "results/cmh/all_cmh.rds")

}
