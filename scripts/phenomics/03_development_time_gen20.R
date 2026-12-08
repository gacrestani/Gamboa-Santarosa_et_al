# 03_development_time_gen20.R
# Purpose: Egg-to-adult development time at generation 20: population-by-sex means,
#          boxplots (Figure 2C, Supplementary Figure 2C) and the linear model
#          reported in Table S1.
# Inputs:  data/phenomics_data/Development Time Gen 20.xlsx  (row 1 holds the hour of each check)
# Outputs: none on disk; leaves the plots and the fitted model for the scripts that source it
# Run:     sourced by 12_multipanel_figures.R and 15_table_s1_phenotype_statistics.R

library(readxl)
library(tidyverse)
library(ggpubr)

path <- "data/phenomics_data/Development Time Gen 20.xlsx"

input_df <- read_excel(path, na = "-", skip = 1, col_types = "text") %>%
  select(-Notes)

hours <- as.numeric(read_excel(path, col_names = F)[1,])
hours <- hours[!is.na(hours)]

input_df[] <- lapply(input_df, as.character)

colnames(input_df) <- c("Population", "Vials", "Sex", paste0("t", hours))

input_df[input_df == "-"] <- NA

timepoint_cols <- grep("^t", names(input_df), value = TRUE)
input_df[timepoint_cols] <- lapply(input_df[timepoint_cols], as.numeric)
# Mean eclosion time is computed per vial first: a "-" marks a check made after
# the vial had finished eclosing, so averaging counts across vials at each time
# point would over-weight the late checks.
counts <- as.matrix(input_df[timepoint_cols])
input_df$vial_mean <- rowSums(sweep(counts, 2, hours, `*`), na.rm = TRUE) /
  rowSums(counts, na.rm = TRUE)

summary_df <- input_df %>%
  group_by(Population, Sex) %>%
  summarise(average = mean(vial_mean), .groups = "drop")

calc_df <- summary_df %>%
  mutate(
    Regime = case_when(
      grepl("EBO|EB", Population) ~ "O-type",
      grepl("CBO|CB", Population) ~ "B-type",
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
    )
  )

calc_df$Treatment <- factor(calc_df$Treatment, levels = c("OBO",
                                                          "OB",
                                                          "nBO",
                                                          "nB"))

# PLOTS

devtime_boxplots <- ggplot(calc_df, aes(x = Regime, y = average, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  theme_bw() +
  scale_y_continuous(breaks = seq(200, 260, by = 20)) +
  coord_cartesian(ylim = c(200, 280)) +
  scale_x_discrete(labels = c(expression("B"["1-10"]), expression("O"["1-10"]))) +
  labs(
    title = "Development time",
    x = NULL,
    y = "Dev. time (hours)"
  ) +
  theme(legend.position = "none") +
  facet_wrap(~Sex) +
  stat_compare_means(comparisons = list(c("B-type", "O-type")), label = "p.signif", method = "t.test", label.y = 266)

devtime_boxplots

devtime_boxplots_anc <- ggplot(calc_df, aes(x = Treatment, y = average, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, aes(group = Treatment)) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  scale_y_continuous(breaks = seq(200, 260, by = 20)) +
  coord_cartesian(ylim = c(200, 280)) +
  scale_x_discrete(labels = c(expression("OBO"["1-5"]),
                              expression("OB"["1-5"]),
                              expression("nBO"["1-5"]),
                              expression("nB"["1-5"]))) +
  theme_bw() +
  labs(
    title = "Development time",
    x = NULL,
    y = "Dev. time (hours)"
  ) +
  theme(legend.position = "none") +
  facet_wrap(~Sex) +
  stat_compare_means(comparisons = list(
    c(1, 2),
    c(3, 4)),
    label = "p.format",
    method = "t.test",
    label.y = 270)


devtime_boxplots_anc

# Statistical analysis
lm_fit_devtime <- lm(average ~ Regime * Ancestry + Sex , data = calc_df)
summary(lm_fit_devtime)

confint(lm_fit_devtime)

