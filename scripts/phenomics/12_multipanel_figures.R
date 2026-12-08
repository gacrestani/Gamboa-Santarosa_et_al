# 12_multipanel_figures.R
# Purpose: Assemble the phenotype panels into Figure 2 and Supplementary
#          Figures 1 and 2.
# Inputs:  the phenotype workbooks, through scripts 01 to 11
# Outputs: results/figures/figure2.jpeg
#          results/figures/supplementary_figure1.jpeg
#          results/figures/supplementary_figure2.jpeg
# Run:     Rscript scripts/phenomics/12_multipanel_figures.R

source("scripts/phenomics/01_mortality_gen20.R")
source("scripts/phenomics/02_longevity_gen20.R")
source("scripts/phenomics/03_development_time_gen20.R")
source("scripts/phenomics/04_fecundity_gen20.R")
source("scripts/phenomics/05_immune_defense_gen22.R")
source("scripts/phenomics/06_body_weight_gen22.R")
source("scripts/phenomics/07_starvation_resistance_gen22.R")
source("scripts/phenomics/08_desiccation_resistance_gen22.R")

library(ggpubr)

# Fixes the jitter of the points, which is drawn when each figure is assembled.
set.seed(1)

# Shared bottom legend carrying both the Regime (fill) and Ancestry (shape)
# guides. The mortality-curve panel (A) has no shape aesthetic, so the legend
# is extracted from a boxplot panel instead and passed via legend.grob.
BoxplotLegend <- function(panel) {
  ggpubr::get_legend(
    panel +
      theme(legend.position = "bottom") +
      guides(shape = guide_legend(override.aes = list(alpha = 1, size = 2))),
    position = "bottom"
  )
}

default <- ggarrange(mortality_curves,
                     longevity_boxplots,
                     devtime_boxplots,
                     fecundity_boxplots,
                     weight_boxplots,
                     starvation_boxplots,
                     desiccation_boxplots,
                     immune_defense_boxplots,
                     labels = c("A", "B", "C", "D", "E", "F", "G", "H"),
                     common.legend = TRUE,
                     legend = "bottom",
                     legend.grob = BoxplotLegend(longevity_boxplots),
                     ncol = 2, nrow = 4)

ancestry <- ggarrange(mortality_curves_anc,
                      longevity_boxplots_anc,
                      devtime_boxplots_anc,
                      fecundity_boxplots_anc,
                      weight_boxplots_anc,
                      starvation_boxplots_anc,
                      desiccation_boxplots_anc,
                      immune_defense_boxplots_anc,
                      labels = c("A", "B", "C", "D", "E", "F", "G", "H"),
                      common.legend = TRUE,
                      legend = "bottom",
                      legend.grob = BoxplotLegend(longevity_boxplots_anc),
                      ncol = 2, nrow = 4)

ggsave("results/figures/figure2.jpeg",
       plot = default,
       width = 8.5, height = 11, units = "in", dpi = 600)

ggsave("results/figures/supplementary_figure2.jpeg",
       plot = ancestry,
       width = 8.5, height = 11, units = "in", dpi = 600)


source("scripts/phenomics/09_mortality_gen12.R")
source("scripts/phenomics/10_longevity_gen12.R")
source("scripts/phenomics/11_development_time_gen14.R")


intermediate <- ggarrange(mortality_curves_gen12,
                            ggarrange(longevity_boxplots_gen12,
                                      devtime_boxplots_gen14,
                                      labels = c("B", "C"),
                                      ncol = 2, nrow = 1),
                          labels = "A",
                          common.legend = TRUE,
                          legend = "bottom",
                          legend.grob = BoxplotLegend(longevity_boxplots_gen12),
                          nrow = 2)

ggsave("results/figures/supplementary_figure1.jpeg",
       plot = intermediate,
       width = 8.5, height = 6, units = "in", dpi = 600)
