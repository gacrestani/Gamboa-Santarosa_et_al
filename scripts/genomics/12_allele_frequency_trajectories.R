# 12_allele_frequency_trajectories.R
# Purpose: Supplementary Figure 6. Allele-frequency change, from generation 1 to
#          the final generation, of the SNPs significant in the O-vs-O CMH test.
# Inputs:  data/processed/processed_snps_regimes_scaled.rds  (01_prepare_snp_tables.R)
#          results/cmh/all_cmh.rds                           (03_cmh_tests.R)
#          results/permutations/permutation_OvsO.tsv         (04_permutation_null.R)
# Outputs: results/figures/supplementary_figure6.jpeg
# Run:     Rscript scripts/genomics/12_allele_frequency_trajectories.R
#
# Layout: the top row holds two panels of means across the ten replicates, at
# FWER 0.05 (left) and FWER 0.01 (right). Below, a 5 x 4 block holds one panel
# per O replicate (columns 1-2 at FWER 0.05, columns 3-4 at FWER 0.01), each
# overlaid with its matched B replicate. O (generation 1 to 20) is blue and B
# (generation 1 to 56) is red: faint lines are SNPs, the bold line the median.
#
# Polarization: each SNP is flipped (freq -> 1 - freq) so that the allele that
# rose in O trends upward. The flip is computed once per FWER level from the
# regime means and applied to every panel of that level, O and B alike.

source("scripts/utils.R")

library(ggplot2)
library(patchwork)

# --- 1. Inputs ---------------------------------------------------------------
snp_table <- readRDS("data/processed/processed_snps_regimes_scaled.rds")
all_cmh   <- readRDS("results/cmh/all_cmh.rds")
perm_null <- ReadPermNull("results/permutations/permutation_OvsO.tsv")

stopifnot(identical(all_cmh$CHROM, snp_table$CHROM),
          identical(all_cmh$POS, snp_table$POS))
pvals <- all_cmh$o20_vs_o01

# FWER levels shown, left column to right column.
fwer_levels <- c("0.05", "0.01")

# --- 2. Helpers --------------------------------------------------------------
# Back-transform the upper-tail quantiles of the max(-log10 p) null into raw-p
# thresholds (type = 1, same convention as 06_annotate_snps.R).
PermThresholds <- function(null) {
  out <- 10^(-as.numeric(quantile(null, probs = c(0.90, 0.95, 0.99, 0.999),
                                  type = 1)))
  names(out) <- c("0.10", "0.05", "0.01", "0.001")
  out
}

# Row indices of SNPs whose p-value crosses the threshold.
SignificantRows <- function(pvals, threshold) {
  which(is.finite(pvals) & pvals > 0 & pvals <= threshold)
}

# Mean replicate allele frequency at one (treatment, generation) cell, computed
# over the supplied rows. Each replicate's alt/N is given equal weight.
MeanRepFreq <- function(rows, treatment, gen) {
  alt <- snp_table[rows, grep(sprintf("^alt_%s_rep[0-9]{2}_gen%s$", treatment, gen),
                              colnames(snp_table)), drop = FALSE]
  cov <- snp_table[rows, grep(sprintf("^N_%s_rep[0-9]{2}_gen%s$", treatment, gen),
                              colnames(snp_table)), drop = FALSE]
  rowMeans(as.matrix(alt) / as.matrix(cov))
}

# Single-replicate allele frequency (alt / N) for one cell. rep is "01".."10".
RepFreq <- function(rows, treatment, gen, rep) {
  alt <- snp_table[rows, sprintf("alt_%s_rep%s_gen%s", treatment, rep, gen)]
  cov <- snp_table[rows, sprintf("N_%s_rep%s_gen%s",   treatment, rep, gen)]
  alt / cov
}

# Apply a per-SNP polarization flip (freq -> 1 - freq where flip is TRUE).
Polarize <- function(freq, flip) ifelse(flip, 1 - freq, freq)

# Long per-SNP frame: snp_id, x in {1, 2}, freq.
MakeLong <- function(start, end) {
  n <- length(start)
  data.frame(snp_id = rep(seq_len(n), times = 2),
             x      = rep(c(1, 2), each = n),
             freq   = c(start, end))
}

# Median at each endpoint.
Summarise <- function(start, end) {
  data.frame(x      = c(1, 2),
             median = c(median(start, na.rm = TRUE), median(end, na.rm = TRUE)))
}

col_o_line   <- "#6baed6"
col_o_median <- "#08519c"
col_b_line   <- "#fc9272"
col_b_median <- "#a50f15"

GetSlopePlot <- function(o_long, b_long, o_summ, b_summ, x_labels, title, subtitle) {
  ggplot() +
    geom_line(data = b_long, aes(x = x, y = freq, group = snp_id),
              color = col_b_line, alpha = 0.05, linewidth = 0.15) +
    geom_line(data = o_long, aes(x = x, y = freq, group = snp_id),
              color = col_o_line, alpha = 0.05, linewidth = 0.15) +
    geom_line(data = o_summ, aes(x = x, y = median, color = "O"), linewidth = 1.1) +
    geom_line(data = b_summ, aes(x = x, y = median, color = "B"), linewidth = 1.1) +
    geom_point(data = o_summ, aes(x = x, y = median, color = "O"), size = 2.2) +
    geom_point(data = b_summ, aes(x = x, y = median, color = "B"), size = 2.2) +
    scale_color_manual(name = NULL, breaks = c("O", "B"),
                       values = c(O = col_o_median, B = col_b_median),
                       labels = c(expression("O"["1-10"]), expression("B"["1-10"]))) +
    scale_x_continuous(breaks = c(1, 2), labels = x_labels, limits = c(0.85, 2.15)) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = "Frequency of selected allele",
         title = title, subtitle = subtitle) +
    theme_bw() +
    theme(plot.subtitle = element_text(size = 9), legend.position = "bottom")
}

x_labels <- c("Generation 1", "Final generation\n(O: 20, B: 56)")

# --- 3. Panel builders -------------------------------------------------------
# Regime-averaged panel (row 1): mean over the 10 O replicates, B overlaid.
SlopeMean <- function(rows, flip, lv) {
  o01 <- MeanRepFreq(rows, "O", "01"); o20 <- MeanRepFreq(rows, "O", "20")
  b01 <- MeanRepFreq(rows, "B", "01"); b56 <- MeanRepFreq(rows, "B", "56")
  GetSlopePlot(MakeLong(Polarize(o01, flip),  Polarize(o20, flip)),
               MakeLong(Polarize(b01, flip),  Polarize(b56, flip)),
               Summarise(Polarize(o01, flip), Polarize(o20, flip)),
               Summarise(Polarize(b01, flip), Polarize(b56, flip)),
               x_labels,
               title    = "Mean across 10 replicates per regime",
               subtitle = NULL)
}

# Single-replicate panel: O_rep<rep> with its matched B_rep<rep> overlaid.
SlopeRep <- function(rows, flip, rep, lv) {
  o01 <- RepFreq(rows, "O", "01", rep); o20 <- RepFreq(rows, "O", "20", rep)
  b01 <- RepFreq(rows, "B", "01", rep); b56 <- RepFreq(rows, "B", "56", rep)
  GetSlopePlot(MakeLong(Polarize(o01, flip),  Polarize(o20, flip)),
               MakeLong(Polarize(b01, flip),  Polarize(b56, flip)),
               Summarise(Polarize(o01, flip), Polarize(o20, flip)),
               Summarise(Polarize(b01, flip), Polarize(b56, flip)),
               x_labels,
               title    = sprintf("Replicate %s", rep),
               subtitle = NULL)
}

# --- 4. Build the panels -----------------------------------------------------
# Significant-SNP sets and a single regime-level polarization flip per FWER level.
thr   <- PermThresholds(perm_null)
sig   <- setNames(lapply(fwer_levels, function(lv)
  SignificantRows(pvals, thr[[lv]])), fwer_levels)
flip  <- setNames(lapply(fwer_levels, function(lv) {
  rows <- sig[[lv]]
  MeanRepFreq(rows, "O", "20") < MeanRepFreq(rows, "O", "01")
}), fwer_levels)

for (lv in fwer_levels) {
  message(sprintf("[12] OvsO: %d SNPs at FWER = %s (p <= %.3e)",
                  length(sig[[lv]]), lv, thr[[lv]]))
}

# Strip redundant axis decoration so labels appear only on the figure's edges:
#   keep_x = FALSE blanks the x tick labels (generation names);
#   keep_y = FALSE drops the y-axis title plus its numeric ticks and tick marks.
EdgeAxes <- function(p, keep_x, keep_y) {
  if (!keep_x) p <- p + theme(axis.text.x = element_blank(),
                              axis.ticks.x = element_blank())
  if (!keep_y) p <- p + theme(axis.title.y = element_blank(),
                              axis.text.y  = element_blank(),
                              axis.ticks.y = element_blank())
  p
}

# Top row: two regime-averaged panels (FWER 0.05, FWER 0.01); both keep all axes.
top_panels <- lapply(fwer_levels, function(lv)
  SlopeMean(sig[[lv]], flip[[lv]], lv))

# Replicate block, filled row by row to match the design layout below:
#   col1 = rep r @0.05, col2 = rep r+5 @0.05, col3 = rep r @0.01, col4 = rep r+5 @0.01
# x labels only on the last row (r == 5); y-axis title only on the first column.
rep_panels <- list()
for (r in 1:5) {
  lo <- sprintf("%02d", r); hi <- sprintf("%02d", r + 5)
  last <- (r == 5)
  rep_panels[[length(rep_panels) + 1]] <- EdgeAxes(SlopeRep(sig[["0.05"]], flip[["0.05"]], lo, "0.05"), last, TRUE)
  rep_panels[[length(rep_panels) + 1]] <- EdgeAxes(SlopeRep(sig[["0.05"]], flip[["0.05"]], hi, "0.05"), last, FALSE)
  rep_panels[[length(rep_panels) + 1]] <- EdgeAxes(SlopeRep(sig[["0.01"]], flip[["0.01"]], lo, "0.01"), last, FALSE)
  rep_panels[[length(rep_panels) + 1]] <- EdgeAxes(SlopeRep(sig[["0.01"]], flip[["0.01"]], hi, "0.01"), last, FALSE)
}

# Big column-group titles: "FWER 0.05" over the left two columns, "FWER 0.01"
# over the right two. Rendered as text-only panels in a thin strip row.
TitlePanel <- function(label) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label,
             fontface = "bold", size = 9) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_void()
}
title_panels <- lapply(fwer_levels, function(lv)
  TitlePanel(sprintf("FWER %s, %s SNPs", lv, format(length(sig[[lv]]), big.mark = ","))))

# --- 5. Compose and save -----------------------------------------------------
# Design rows, top to bottom: a thin title strip (A | B), the two averaged
# panels (C | D), then the 5 x 4 replicate block (E..X). Each title and each
# averaged panel spans its two-column half. Patchwork maps the supplied plots to
# the area letters alphabetically, which here equals reading order, so the plot
# list is ordered titles, means, then replicate panels row by row.
design <- "
AABB
CCDD
EFGH
IJKL
MNOP
QRST
UVWX
"

supp_grid <- wrap_plots(c(title_panels, top_panels, rep_panels), design = design) +
  plot_layout(guides = "collect", heights = c(0.18, 1.5, 1, 1, 1, 1, 1)) &
  theme(legend.position = "bottom")

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
ggsave(
  "results/figures/supplementary_figure6.jpeg",
  supp_grid,
  width = 15,
  height = 20,
  units = "in",
  dpi = 200,
  limitsize = FALSE
)

message("[12] Wrote results/figures/supplementary_figure6.jpeg")
