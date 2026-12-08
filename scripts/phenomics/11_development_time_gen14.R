# 11_development_time_gen14.R
# Purpose: Development time at generation 14: boxplots (Supplementary Figure 1C)
#          and the linear model reported in Table S1.
# Inputs:  data/phenomics_data/Development Time Gen 14.xlsx
# Outputs: none on disk; leaves the plots and the fitted model for the scripts that source it
# Run:     sourced by 12_multipanel_figures.R and 15_table_s1_phenotype_statistics.R

library(readxl)
library(tidyverse)
library(ggpubr)

input_df <- read_excel("data/phenomics_data/Development Time Gen 14.xlsx", skip = 1, col_types = "text", na = "NA")

time <- read_excel("data/phenomics_data/Development Time Gen 14.xlsx")[1,]
hours <- colnames(time)
hours <- as.numeric(hours[4:length(hours)])

colnames(input_df) <- c("Population", "Vials", "Sex", paste0("t", hours))

timepoint_cols <- grep("^t", names(input_df), value = TRUE)
input_df[timepoint_cols] <- lapply(input_df[timepoint_cols], as.numeric)
# Mean eclosion time is computed per vial first: empty cells are checks with no
# flies recorded, so averaging counts across vials at each time point would
# over-weight the late checks.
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

devtime_boxplots_gen14 <- ggplot(calc_df, aes(x = Regime, y = average, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  theme_bw() +
  scale_y_continuous(breaks = seq(180, 260, by = 20)) +
  coord_cartesian(ylim = c(175, 260)) +
  scale_x_discrete(labels = c(expression("B"["1-10"]), expression("O"["1-10"]))) +
  labs(
    title = "Development time - generation 14",
    x = NULL,
    y = "Dev. time (hours)"
  ) +
  theme(legend.position = "none") +
  facet_wrap(~Sex) +
  stat_compare_means(comparisons = list(c("B-type", "O-type")), label = "p.format", method = "t.test", label.y = 240)

devtime_boxplots_anc_gen14 <- ggplot(calc_df, aes(x = Treatment, y = average, fill = Regime)) +
  geom_boxplot(width = 0.6, aes(group = Treatment)) +
  scale_fill_manual(values = c("B-type" = "#E43A3F", "O-type" = "#377EB8")) +
  scale_y_continuous(breaks = seq(180, 260, by = 20)) +
  coord_cartesian(ylim = c(175, 260)) +
  scale_x_discrete(labels = c(expression("OBO"["1-5"]),
                              expression("OB"["1-5"]),
                              expression("nBO"["1-5"]),
                              expression("nB"["1-5"]))) +
  theme_bw() +
  labs(
    title = "Development time - generation 14",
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
    label.y = 240)


# Statistical analysis
lm_fit_devtime <- lm(average ~ Regime * Ancestry + Sex , data = calc_df)
summary(lm_fit_devtime)
