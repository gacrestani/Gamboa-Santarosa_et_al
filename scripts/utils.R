# utils.R
# Purpose: Helpers shared by the genomics scripts: sample filtering, allele
#          frequencies, permutation thresholds and the Manhattan plot.
# Run:     sourced by other scripts, not run on its own.

# Global option: affects every script that sources this file.
options(scipen = 999)

# Per-replicate diploid pool size used in the experimental design. ScaleSnpTable
# rescales every replicate's coverage to this value so downstream tests see a
# uniform sequencing depth across samples.
POOL_SIZE <- 100L


# Subset an SNP table to the alt_ / N_ columns of two (treatment, generation)
# cells.
FilterSamples <-
  function(
    snp_table,
    treatment1,
    gen1,
    treatment2,
    gen2) {

    pat1 <- sprintf("^(alt|N)_%s_rep[0-9]{2}_gen%s$", treatment1, gen1)
    pat2 <- sprintf("^(alt|N)_%s_rep[0-9]{2}_gen%s$", treatment2, gen2)
    snp_table[, grep(paste(pat1, pat2, sep = "|"), colnames(snp_table))]
  }


# Replicate IDs (as 2-character strings like "01".."10") extracted from the
# alt_ column names of an SNP table.
CountReplicates <-
  function(
    snp_table) {

    alt_cols <- grep("^alt_", colnames(snp_table), value = TRUE)
    reps <- sub(".*_rep([0-9]{2})_.*", "\\1", alt_cols)
    if (any(!grepl("^[0-9]{2}$", reps))) {
      stop("CountReplicates: some alt_ column names did not match the ",
           "expected _rep<NN>_ pattern.")
    }
    unique(reps)
  }


# Per-sample allele frequency matrix (alt / N) for every alt_/N_ column pair.
# Columns are paired by position, which assumes alt_<sample> and N_<sample>
# appear in the same sample order.
GetFreq <-
  function(
    snp_table) {

    alt <- snp_table[, grep("^alt_", colnames(snp_table))]
    cov <- snp_table[, grep("^N_",   colnames(snp_table))]
    stopifnot(identical(sub("^alt_", "", colnames(alt)),
                        sub("^N_", "", colnames(cov))))
    alt / cov
  }


# -----------------------------------------------------------------------------
# Plotting helpers for the Manhattan-plot scripts.
# ggplot2 must be loaded by the caller.
# -----------------------------------------------------------------------------

# Read a permutation null distribution (per-iteration genome-wide max
# -log10(p)) from a permutation_*.tsv produced by 04_permutation_null.R.
ReadPermNull <- function(path) {
  read.table(path, header = TRUE, sep = "\t")$max_neglog10p
}


# -log10(p) with NA in place of Inf/NaN. A few CMH p-values are exactly 0
# (sites monomorphic in every stratum after coverage scaling); they are
# dropped, not plotted.
SafeNegLog10 <- function(p) {
  y <- -log10(p)
  y[!is.finite(y)] <- NA
  y
}


# Manhattan plot helper. If permutation_null_distribution is supplied (a
# vector of per-iteration genome-wide max(-log10(p)) from a permutation test),
# four threshold lines are drawn at the upper-tail quantiles corresponding to
# alpha = 10%, 5%, 1%, 0.1%. Otherwise no threshold lines.
GetManhattanPlot <- function(
  my_dataframe,
  Y,
  permutation_null_distribution = NULL,
  show_legend = TRUE,
  title       = "Manhattan Plot",
  x_label     = TRUE,
  y_label     = "-log10(p)",
  palette     = "blue",
  y_limit_up  = 100,
  y_limit_down = 0
) {

  ChromMidpoint <- function(chrom) {
    pos <- my_dataframe$ABS_POS[my_dataframe$CHROM == chrom]
    (min(pos) + max(pos)) / 2
  }
  axis_set <- vapply(c("2L", "2R", "3L", "3R", "X"),
                     ChromMidpoint, numeric(1))

  chrom_pair <- switch(palette,
                       blue = c("steelblue1", "steelblue4"),
                       red  = c("firebrick1", "firebrick4"),
                       grey = c("black",      "grey"))
  chrom_colors <- setNames(rep(chrom_pair, length.out = length(axis_set)),
                           names(axis_set))

  perm_palette <- c("10%"  = "gold",
                    "5%"   = "orange",
                    "1%"   = "red",
                    "0.1%" = "darkred")

  has_thresholds <- !is.null(permutation_null_distribution)

  if (has_thresholds) {
    thr_yvals <- as.numeric(quantile(permutation_null_distribution,
                                     probs = c(0.90, 0.95, 0.99, 0.999),
                                     type  = 1))
    thr_df <- data.frame(threshold = thr_yvals,
                         label     = names(perm_palette),
                         stringsAsFactors = FALSE)
    color_values <- c(chrom_colors, perm_palette)
  } else {
    thr_df       <- NULL
    color_values <- chrom_colors
  }

  show_thr_legend <- has_thresholds && show_legend

  p <- ggplot(my_dataframe,
              aes(x = ABS_POS, y = Y, color = as.factor(CHROM))) +
    geom_point(alpha = 0.75, size = 0.75) +
    scale_x_continuous(
      breaks = axis_set,
      labels = if (x_label) names(axis_set) else NULL
    ) +
    ylim(y_limit_down, y_limit_up) +
    scale_color_manual(
      values = color_values,
      breaks = if (show_thr_legend) thr_df$label else NULL,
      name   = NULL,
      guide  = if (show_thr_legend) "legend"     else "none"
    ) +
    labs(x = NULL, y = y_label) +
    theme_bw() +
    theme(legend.position = if (show_thr_legend) "bottom" else "none") +
    ggtitle(title)

  if (has_thresholds) {
    p <- p + geom_hline(data = thr_df,
                        aes(yintercept = threshold, color = label),
                        linewidth = 0.5)
  }

  p
}
