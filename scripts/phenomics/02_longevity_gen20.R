# 02_longevity_gen20.R
# Purpose: Longevity at generation 20: population-by-sex means, boxplots (Figure 2B,
#          Supplementary Figure 2B) and the linear model reported in Table S1.
# Inputs:  data/phenomics_data/Longevity Gen 20.xlsx
# Outputs: none on disk; leaves the plots and the fitted model for the scripts that source it
# Run:     sourced by 12_multipanel_figures.R and 15_table_s1_phenotype_statistics.R

library(readxl)
library(tidyverse)
library(ggpubr)

input_df <- read_excel("data/phenomics_data/Longevity Gen 20.xlsx") %>%
  select(-sign, -Notes)

days <- as.numeric(colnames(input_df)[3:ncol(input_df)])
days <- c(0, days[-1] - days[1])
d_days <- paste0("d", days)
colnames(input_df) <- c("Cage", "Sex", d_days)

longevity_df <- input_df[d_days]
pop_sizes <- rowSums(longevity_df)
longevity_df <- sweep(longevity_df, MARGIN = 2, days, `*`)

mean_cage_longevity <- rowSums(longevity_df) / pop_sizes
summary_df <- cbind(input_df[, 1:2], mean_cage_longevity)

summary_df <- summary_df %>%
  mutate(Population = str_remove(Cage, " \\(.*\\)")) %>%
  group_by(Population, Sex) %>%
  summarise(across(where(is.numeric), mean), .groups = "drop")

calc_df <- summary_df %>%
  mutate(
    mean_pop_longevity = mean_cage_longevity,
    Population = summary_df$Population,
    Regime = case_when(
      grepl("EB|EBO", Population) ~ "O-type",
      grepl("CB|CBO", Population) ~ "B-type",
      TRUE ~ NA_character_
    ),
    Ancestry = case_when(
      grepl("CBO|EBO", Population) ~ "BO",
      grepl("CB|EB", Population) ~ "B",
      TRUE ~ NA_character_
    ),
    Sex = case_when(
      grepl("F", Sex) ~ "Female",
      grepl("M", Sex) ~ "Male"
    ),
    Replicate = as.factor(gsub("\\D", "", Population)),
    Treatment = case_when(
      grepl("EBO", Population) ~ "OBO",
      grepl("EB", Population) ~ "OB",
      grepl("CBO", Population) ~ "nBO",
      grepl("CB", Population) ~ "nB",
      TRUE ~ NA_character_
    )
  )

calc_df$Treatment <- factor(calc_df$Treatment, levels = c("OBO",
                                                          "OB",
                                                          "nBO",
                                                          "nB"))



# PLOTS
longevity_boxplots <- ggplot(calc_df, aes(x = Regime, y = mean_pop_longevity, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  scale_y_continuous(limits = c(28, 80), breaks = seq(30, 80, by = 10)) +
  scale_x_discrete(labels = c(expression("B"["1-10"]), expression("O"["1-10"]))) +
  theme_bw() +
  labs(
    title = "Longevity",
    x = NULL,
    y = "Longevity (days)"
  ) +
  theme(legend.position = "none") +
  facet_wrap(~Sex) +
  stat_compare_means(comparisons = list(c("B-type", "O-type")), label = "p.signif", method = "t.test", label.y = 72)

longevity_boxplots



longevity_boxplots_anc <- ggplot(calc_df, aes(x = Treatment, y = mean_pop_longevity, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, aes(group = Treatment)) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  scale_y_continuous(limits = c(28, 80), breaks = seq(30, 80, by = 10)) +
  scale_x_discrete(labels = c(expression("OBO"["1-5"]),
                              expression("OB"["1-5"]),
                              expression("nBO"["1-5"]),
                              expression("nB"["1-5"]))) +
  theme_bw() +
  labs(
    title = "Longevity",
    x = NULL,
    y = "Longevity (days)"
  ) +
  theme(legend.position = "none") +
  facet_wrap(~Sex) +
  stat_compare_means(comparisons = list(
    c(1, 2),
    c(3, 4)),
    label = "p.format",
    method = "t.test",
    label.y = 70)

longevity_boxplots_anc

# Statistical analysis: linear model on population-by-sex mean longevity
lm_fit_longevity <- lm(mean_pop_longevity ~ Regime*Ancestry + Sex, data = calc_df)
summary(lm_fit_longevity)

confint(lm_fit_longevity)