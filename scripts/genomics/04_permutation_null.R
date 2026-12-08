# 04_permutation_null.R
# Purpose: Permutation null of the genome-wide maximum -log10(p) of the CMH test,
#          used for the FWER thresholds in Figure 4 and Supplementary Figures 7-9.
#          Each iteration shuffles the 20 samples of a comparison among the
#          sample labels and records the largest finite -log10(p).
# Inputs:  data/processed/processed_snps_regimes_scaled.rds  (01_prepare_snp_tables.R)
# Outputs: results/permutations/permutation_<comparison>.tsv  (iteration, max_neglog10p, seed)
# Run:     Rscript scripts/genomics/04_permutation_null.R     # O gen 1 vs O gen 20
#          TREATMENT1=B GEN1=01 TREATMENT2=B GEN2=56 \
#            OUT_FILE=results/permutations/permutation_BvsB.tsv \
#            Rscript scripts/genomics/04_permutation_null.R
#          TREATMENT1=O GEN1=20 TREATMENT2=B GEN2=56 BASE_SEED=20260430 \
#            OUT_FILE=results/permutations/permutation_OvsB.tsv \
#            Rscript scripts/genomics/04_permutation_null.R
#          1000 iterations, about 60 s each. Resumable: iteration i always uses
#          seed BASE_SEED + i. N_ITER=2 gives a quick test run.

t_global <- Sys.time()

# --- 1. Setup ---------------------------------------------------------------
Sys.setenv(CMH_FUNCTIONS_ONLY = "TRUE")
suppressMessages(source("scripts/genomics/03_cmh_tests.R"))

snp_table <- readRDS("data/processed/processed_snps_regimes_scaled.rds")

n_iter        <- as.integer(Sys.getenv("N_ITER", "1000"))
base_seed     <- as.integer(Sys.getenv("BASE_SEED", "123456"))

treatment1 <- Sys.getenv("TREATMENT1", "O")
gen1       <- Sys.getenv("GEN1",       "01")
treatment2 <- Sys.getenv("TREATMENT2", "O")
gen2       <- Sys.getenv("GEN2",       "20")

out_file <- Sys.getenv("OUT_FILE",
                       "results/permutations/permutation_OvsO.tsv")
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

# Canonical interleaved order: <t1>_rep01_<g1>, <t2>_rep01_<g2>, <t1>_rep02_<g1>, ...
canonical_alt <- as.vector(rbind(
  paste0("alt_", treatment1, "_rep", sprintf("%02d", 1:10), "_gen", gen1),
  paste0("alt_", treatment2, "_rep", sprintf("%02d", 1:10), "_gen", gen2)
))
canonical_n   <- as.vector(rbind(
  paste0("N_",   treatment1, "_rep", sprintf("%02d", 1:10), "_gen", gen1),
  paste0("N_",   treatment2, "_rep", sprintf("%02d", 1:10), "_gen", gen2)
))

miss <- setdiff(c(canonical_alt, canonical_n), colnames(snp_table))
if (length(miss) > 0) {
  stop("missing columns in snp_table: ", paste(miss, collapse = ", "))
}

# --- 2. Helpers -------------------------------------------------------------

# Permute the data of the 20 sample columns participating in the comparison.
# Column NAMES stay in the canonical order; the (alt, N) data for biological
# sample i move together to position perm[i].
ShuffleSamples <- function(snp_table) {
  perm    <- sample(20)
  alt_idx <- match(canonical_alt, colnames(snp_table))
  n_idx   <- match(canonical_n,   colnames(snp_table))
  snp_table[, alt_idx] <- snp_table[, alt_idx[perm]]
  snp_table[, n_idx]   <- snp_table[, n_idx[perm]]
  snp_table
}

CountDone <- function(path) {
  if (!file.exists(path)) return(0L)
  length(readLines(path, warn = FALSE)) - 1L  # minus header
}

EnsureHeader <- function(path, stat_name) {
  if (!file.exists(path)) {
    writeLines(sprintf("iteration\t%s\tseed", stat_name), path)
  }
}

# --- 3. Resume bookkeeping --------------------------------------------------
EnsureHeader(out_file, "max_neglog10p")
done <- CountDone(out_file)

to_do <- setdiff(seq_len(n_iter), seq_len(done))
message(sprintf("[perm] %s_%s vs %s_%s — resuming at iter %d of %d (%d remaining)",
                treatment1, gen1, treatment2, gen2,
                done + 1L, n_iter, length(to_do)))

# --- 4. Main loop -----------------------------------------------------------
for (i in to_do) {
  t0 <- Sys.time()
  set.seed(base_seed + i)
  perm_table <- ShuffleSamples(snp_table)

  pvals <- CmhTest(perm_table, treatment1, gen1, treatment2, gen2)
  # p-values of exactly 0 (sites monomorphic in every stratum) are skipped, as
  # they are when candidates are called in 06_annotate_snps.R.
  stat_a  <- -log10(min(pvals[pvals > 0], na.rm = TRUE))
  cat(sprintf("%d\t%.10g\t%d\n", i, stat_a, base_seed + i),
      file = out_file, append = TRUE)

  message(sprintf("[perm] iter %d/%d  max(-log10 p)=%.3g  elapsed=%s",
                  i, n_iter, stat_a,
                  format(round(difftime(Sys.time(), t0, units = "secs"), 1))))
}

message(sprintf("[perm] done. total elapsed = %s",
                format(round(difftime(Sys.time(), t_global, units = "mins"), 1))))
