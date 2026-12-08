# 05_manhattan_plots.R
# Purpose: Manhattan plots of the CMH tests with permutation FWER thresholds:
#          O across generations (Figure 4), B across generations (Supplementary
#          Figure 8) and O vs B (Supplementary Figure 9).
# Inputs:  results/cmh/all_cmh.rds  (03_cmh_tests.R)
#          results/permutations/permutation_{OvsO,BvsB,OvsB}.tsv  (04_permutation_null.R)
# Outputs: results/figures/figure4.jpeg
#          results/figures/supplementary_figure8.jpeg
#          results/figures/supplementary_figure9.jpeg
# Run:     Rscript scripts/genomics/05_manhattan_plots.R

source("scripts/utils.R")

library(ggplot2)
library(ggpubr)

all_cmh <- readRDS("results/cmh/all_cmh.rds")

# Permutation null distributions.
perm_null_o             <- ReadPermNull("results/permutations/permutation_OvsO.tsv")
perm_null_b   <- ReadPermNull("results/permutations/permutation_BvsB.tsv")
perm_null_ovb <- ReadPermNull("results/permutations/permutation_OvsB.tsv")

# One y-axis limit for all three figures, so they can be compared directly.
y_limit_up <- 300

# O vs O (Figure 4). All three panels use the ten-replicate O null.
cmh_O <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$o20_vs_o01),
    permutation_null_distribution = perm_null_o,
    title = expression(paste("O"["1-10"], " generation 20 vs. O"["1-10"], " generation 1")),
    x_label = FALSE,
    y_label = " ",
    palette = "blue",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_OBO <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$obo20_vs_obo01),
    permutation_null_distribution = perm_null_o,
    title = expression(paste("OBO"["1-5"], " generation 20 vs. OBO"["1-5"], " generation 1")),
    x_label = FALSE,
    y_label = expression(paste("-log"["10"], "(p-value)")),
    palette = "blue",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_OB <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$ob20_vs_ob01),
    permutation_null_distribution = perm_null_o,
    title = expression(paste("OB"["1-5"], " generation 20 vs. OB"["1-5"], " generation 1")),
    x_label = TRUE,
    y_label = " ",
    palette = "blue",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_o_grid <- ggarrange(
  cmh_O,
  cmh_OBO,
  cmh_OB,
  labels = c("A", "B", "C"),
  ncol = 1,
  nrow = 3,
  align = "v",
  common.legend = TRUE,
  legend = "bottom"
)

# B vs B (Supplementary Figure 8). All three panels use the ten-replicate B null.
cmh_B <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$b56_vs_b01),
    permutation_null_distribution = perm_null_b,
    title = expression(paste("B"["1-10"], " generation 56 vs. B"["1-10"], " generation 1")),
    x_label = FALSE,
    y_label = NULL,
    palette = "red",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_nBO <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$nbo56_vs_nbo01),
    permutation_null_distribution = perm_null_b,
    title = expression(paste("nBO"["1-5"], " generation 56 vs. nBO"["1-5"], " generation 1")),
    x_label = FALSE,
    y_label = expression(paste("-log"["10"], "(p-value)")),
    palette = "red",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_nB <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$nb56_vs_nb01),
    permutation_null_distribution = perm_null_b,
    title = expression(paste("nB"["1-5"], " generation 56 vs. nB"["1-5"], " generation 1")),
    x_label = TRUE,
    y_label = NULL,
    palette = "red",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_b_grid <- ggarrange(
  cmh_B,
  cmh_nBO,
  cmh_nB,
  labels = c("A", "B", "C"),
  ncol = 1,
  nrow = 3,
  align = "v",
  common.legend = TRUE,
  legend = "bottom"
)

# O vs B (Supplementary Figure 9). All three panels use the ten-replicate O-vs-B null.
cmh_OvsB <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$o20_vs_b56),
    permutation_null_distribution = perm_null_ovb,
    title = expression(paste("O"["1-10"], " generation 20 vs. B"["1-10"], " generation 56")),
    x_label = FALSE,
    y_label = NULL,
    palette = "grey",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_OBOvsnBO <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$obo20_vs_nbo56),
    permutation_null_distribution = perm_null_ovb,
    title = expression(paste("OBO"["1-5"], " generation 20 vs. nBO"["1-5"], " generation 56")),
    x_label = FALSE,
    y_label = expression(paste("-log"["10"], "(p-value)")),
    palette = "grey",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_OBvsnB <-
  GetManhattanPlot(
    my_dataframe = all_cmh,
    Y = SafeNegLog10(all_cmh$ob20_vs_nb56),
    permutation_null_distribution = perm_null_ovb,
    title = expression(paste("OB"["1-5"], " generation 20 vs. nB"["1-5"], " generation 56")),
    x_label = TRUE,
    y_label = NULL,
    palette = "grey",
    y_limit_up = y_limit_up,
    y_limit_down = 0)

cmh_o_vs_b_grid <- ggarrange(
  cmh_OvsB,
  cmh_OBOvsnBO,
  cmh_OBvsnB,
  labels = c("A", "B", "C"),
  ncol = 1,
  nrow = 3,
  align = "v",
  common.legend = TRUE,
  legend = "bottom"
)

# Save figures
ggsave(
  "results/figures/figure4.jpeg",
  cmh_o_grid,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)

ggsave(
  "results/figures/supplementary_figure8.jpeg",
  cmh_b_grid,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)

ggsave(
  "results/figures/supplementary_figure9.jpeg",
  cmh_o_vs_b_grid,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)
