# 07_starvation_resistance_gen22.R
# Purpose: Starvation resistance at generation 22: mean time to death per population
#          and sex, boxplots (Figure 2F, Supplementary Figure 2F) and the linear
#          model reported in Table S1.
# Inputs:  data/phenomics_data/Starvation Resistance Gen 22.xlsx
# Outputs: none on disk; leaves the plots and the fitted model for the scripts that source it
# Run:     sourced by 12_multipanel_figures.R and 15_table_s1_phenotype_statistics.R

library(readxl)
library(tidyverse)
library(ggpubr)

file_path <- "data/phenomics_data/Starvation Resistance Gen 22.xlsx"

read_transposed_xlsx <- function(file) {
  df <- read_excel(file, col_names = FALSE)
  dft <- as.data.frame(t(df[-1]), stringsAsFactors = FALSE)
  names(dft) <- df[[1]]
  dft <- as.data.frame(lapply(dft, type.convert))
  return(dft)
}

input_df <- read_transposed_xlsx(file_path)
colnames(input_df) <- c("Population", "Vial", seq(from = 3, to = 180, by = 3))

hour_cols <- setdiff(names(input_df), c("Population", "Vial"))
hour_vals <- as.numeric(hour_cols)

# Mean time to death is computed per vial first: checks stop once a vial has no
# survivors, so averaging the cumulative counts across vials at each hour would
# lose the deaths of the vials that had already finished.
input_df$vial_mean <- apply(as.matrix(input_df[hour_cols]), 1, function(cumulative) {
  seen <- !is.na(cumulative)
  deaths <- diff(c(0, cumulative[seen]))
  sum(deaths * hour_vals[seen]) / sum(deaths)
})

summary_df <- input_df %>%
  separate(Vial, into = c("Sex", "Vial"), sep = 1) %>%
  group_by(Population, Sex) %>%
  summarise(avg_survival = mean(vial_mean), .groups = "drop")

calc_df <- summary_df %>%
  mutate(
    Regime = case_when(
      grepl("EB|EBO", Population) ~ "O-type",
      grepl("CB|CBO", Population) ~ "B-type",
      TRUE ~ NA_character_
    ),
    Sex = case_when(
      grepl("F", Sex) ~ "Female",
      grepl("M", Sex) ~ "Male"
    ),
    Ancestry = case_when(
      grepl("EBO|CBO", Population) ~ "BO",
      grepl("EB|CB", Population) ~ "B",
      TRUE ~ NA_character_
    ),
    Treatment = case_when(
      grepl("EB[1-9]", Population) ~ "OB",
      grepl("EBO", Population) ~ "OBO",
      grepl("CB[1-9]", Population) ~ "nB",
      grepl("CBO", Population) ~ "nBO",
      TRUE ~ NA_character_
    ),
    Replicate = as.factor(gsub("\\D", "", Population)),
    Sex = factor(Sex),
    Regime = factor(Regime)
  )

calc_df$Treatment <- factor(calc_df$Treatment, levels = c("OBO",
                                                          "OB",
                                                          "nBO",
                                                          "nB"))


# PLOTS
starvation_boxplots <- ggplot(calc_df, aes(x = Regime, y = avg_survival, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  scale_y_continuous(breaks = seq(25, 125, by = 25)) +
  coord_cartesian(ylim = c(20, 135)) +
  scale_x_discrete(labels = c(expression("B"["1-10"]), expression("O"["1-10"]))) +
  labs(
    title = "Starvation resistance",
    x = NULL,
    y = "Survival (hours)"
  ) +
  theme_bw() +
  theme(legend.position = "none") +
  facet_wrap(~Sex) +
  stat_compare_means(comparisons = list(c("B-type", "O-type")), label = "p.signif", method = "t.test")

starvation_boxplots

starvation_boxplots_anc <- ggplot(calc_df, aes(x = Treatment, y = avg_survival, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, aes(group = Treatment)) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  scale_y_continuous(breaks = seq(25, 125, by = 25)) +
  coord_cartesian(ylim = c(20, 135)) +
  scale_x_discrete(labels = c(expression("OBO"["1-5"]),
                              expression("OB"["1-5"]),
                              expression("nBO"["1-5"]),
                              expression("nB"["1-5"]))) +
  
  labs(
    title = "Starvation resistance",
    x = NULL,
    y = "Survival (hours)"
  ) +
  theme_bw() +
  theme(legend.position = "none") +
  facet_wrap(~Sex) +
  stat_compare_means(comparisons = list(
    c(1, 2),
    c(3, 4)),
    label = "p.format",
    method = "t.test",
    label.y = 120)

starvation_boxplots_anc

# Statistical Analysis
lm_fit_starvation <- lm(avg_survival ~ Regime * Ancestry + Sex, data = calc_df)
summary(lm_fit_starvation)

confint(lm_fit_starvation)