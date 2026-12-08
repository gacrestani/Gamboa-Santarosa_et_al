# 04_fecundity_gen20.R
# Purpose: Fecundity at generation 20: per-female egg output per population,
#          boxplots (Figure 2D, Supplementary Figure 2D), the fecundity
#          figure (Supplementary Figure 5) and the linear models in Table S1.
# Inputs:  data/phenomics_data/Fecundity Gen 20.xlsx
#          data/phenomics_data/Dry and Wet Weight Gen 22.xlsx
# Outputs: results/figures/supplementary_figure5.jpeg  (only when run directly)
# Run:     Rscript scripts/phenomics/04_fecundity_gen20.R
#          (also sourced by scripts 12 to 15)

library(readxl)
library(dplyr)
library(purrr)
library(tidyr)
library(ggplot2)
library(ggpubr)

file_path <- "data/phenomics_data/Fecundity Gen 20.xlsx"
sheets <- excel_sheets(file_path)[4:length(excel_sheets(file_path))]

vial_cols <- c("Population-Vial #...1", "Population-Vial #...4", "Population-Vial #...7", "Population-Vial #...10")
egg_cols  <- c("# of eggs...2", "# of eggs...5", "# of eggs...8", "# of eggs...11")
needed_cols <- c(vial_cols, egg_cols)

# 4 females + 4 males per vial; egg counts are per vial per day.
N_FEMALES <- 4
# Vials drop out as their flies die, so days with most vials still alive form a
# comparable "early" window; the rest is survivor-dominated "late" fecundity.
EARLY_DAYS <- 1:21

read_and_reshape <- function(sheet_name) {
  df <- read_excel(file_path, sheet = sheet_name, skip = 2) %>%
    select(any_of(needed_cols)) %>%
    mutate(across(everything(), as.character))

  colnames(df) <- c("vial_1", "vial_2", "vial_3", "vial_4",
                    "eggs_1", "eggs_2", "eggs_3", "eggs_4")

  bind_rows(
    df %>% transmute(vial = vial_1, eggs = eggs_1),
    df %>% transmute(vial = vial_2, eggs = eggs_2),
    df %>% transmute(vial = vial_3, eggs = eggs_3),
    df %>% transmute(vial = vial_4, eggs = eggs_4)
  ) %>%
    filter(!(is.na(vial) & is.na(eggs))) %>%
    mutate(sheet = sheet_name)
}

input_df <- map_dfr(sheets, read_and_reshape) %>%
  separate(vial, into = c("Population", "Vial"), sep = "-") %>%
  mutate(
    eggs = suppressWarnings(as.numeric(eggs)),
    Day  = as.integer(factor(sheet, levels = sheets)),
    Regime = case_when(
      grepl("EB|EBO", Population) ~ "O-type",
      grepl("CB|CBO", Population) ~ "B-type",
      TRUE ~ NA_character_
    ),
    Ancestry = case_when(
      grepl("EBO|CBO", Population) ~ "BO",
      grepl("EB|CB", Population) ~ "B",
      TRUE ~ NA_character_
    ),
    Replicate = as.factor(gsub("\\D", "", Population)),
    Treatment = case_when(
      grepl("EB[1-9]", Population) ~ "OB",
      grepl("EBO", Population) ~ "OBO",
      grepl("CB[1-9]", Population) ~ "nB",
      grepl("CBO", Population) ~ "nBO",
      TRUE ~ NA_character_
    )
  )

meta <- input_df %>%
  distinct(Population, Regime, Ancestry, Replicate, Treatment)

treatment_levels <- c("OBO", "OB", "nBO", "nB")

# ---- Population-level metrics (experimental unit = population, n = 20) --------

# Mean daily fecundity per female (rate while alive): grand mean over all
# vial-day egg counts, divided by the number of females per vial.
rate_df <- input_df %>%
  group_by(Population) %>%
  summarise(eggs_per_female = mean(eggs, na.rm = TRUE) / N_FEMALES, .groups = "drop") %>%
  left_join(meta, by = "Population")

# Lifetime total fecundity per female: sum of daily counts per vial over the
# whole assay (post-death days contribute zero), averaged across vials.
total_df <- input_df %>%
  group_by(Population, Vial) %>%
  summarise(vial_total = sum(eggs, na.rm = TRUE), .groups = "drop") %>%
  group_by(Population) %>%
  summarise(total_per_female = mean(vial_total) / N_FEMALES, .groups = "drop") %>%
  left_join(meta, by = "Population")

# Early vs late daily fecundity per female.
window_df <- input_df %>%
  mutate(Window = if_else(Day %in% EARLY_DAYS, "Early (days 1-21)", "Late (days 22+)")) %>%
  group_by(Population, Window) %>%
  summarise(eggs_per_female = mean(eggs, na.rm = TRUE) / N_FEMALES, .groups = "drop") %>%
  left_join(meta, by = "Population")

# Daily trajectory per population (for the fecundity curves).
daily_pop_df <- input_df %>%
  group_by(Population, Day) %>%
  summarise(eggs_per_female = mean(eggs, na.rm = TRUE) / N_FEMALES, .groups = "drop") %>%
  filter(is.finite(eggs_per_female)) %>%
  left_join(meta, by = "Population")

# Carry Treatment factor ordering onto every population-level frame.
order_treatment <- function(df) {
  df$Treatment <- factor(df$Treatment, levels = treatment_levels)
  df
}
rate_df   <- order_treatment(rate_df)
total_df  <- order_treatment(total_df)
window_df <- order_treatment(window_df)

# calc_df is read by the multipanel figure, the phenotype PCA and Table S1.
calc_df <- rate_df

regime_fill <- c("B-type" = "#E43A3F", "O-type" = "#377EB8")
regime_x_labels <- c(expression("B"["1-10"]), expression("O"["1-10"]))
treatment_x_labels <- c(expression("OBO"["1-5"]), expression("OB"["1-5"]),
                        expression("nBO"["1-5"]), expression("nB"["1-5"]))


# PLOTS (main panels: mean daily fecundity per female) ------------------------

fecundity_boxplots <- ggplot(rate_df, aes(x = Regime, y = eggs_per_female, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = regime_fill) +
  scale_y_continuous(limits = c(20, 55), breaks = seq(20, 50, by = 10)) +
  scale_x_discrete(labels = regime_x_labels) +
  theme_bw() +
  labs(title = "Daily fecundity", x = NULL, y = "Eggs per female per day") +
  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("B-type", "O-type")),
                     label = "p.signif", method = "t.test", label.y = 50)

fecundity_boxplots

fecundity_boxplots_anc <- ggplot(rate_df, aes(x = Treatment, y = eggs_per_female, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, aes(group = Treatment)) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = regime_fill) +
  scale_y_continuous(limits = c(20, 55), breaks = seq(20, 50, by = 10)) +
  scale_x_discrete(labels = treatment_x_labels) +
  theme_bw() +
  labs(title = "Daily fecundity", x = NULL, y = "Eggs per female per day") +
  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c(1, 2), c(3, 4)),
                     label = "p.format", method = "t.test", label.y = 52)

fecundity_boxplots_anc


# Supplementary Figure 5: trajectories, ancestry, lifetime total, early/late ---

# Panel A: daily fecundity trajectory by selection regime.
regime_traj <- daily_pop_df %>%
  group_by(Day, Regime) %>%
  summarise(eggs_per_female = mean(eggs_per_female, na.rm = TRUE), .groups = "drop")

boundary_annotation <- list(
  geom_vline(xintercept = max(EARLY_DAYS), linetype = "dashed", color = "grey60"),
  annotate("text", x = max(EARLY_DAYS) - 1, y = Inf, label = "early",
           hjust = 1, vjust = 1.5, size = 2.8, color = "grey40"),
  annotate("text", x = max(EARLY_DAYS) + 1, y = Inf, label = "late",
           hjust = 0, vjust = 1.5, size = 2.8, color = "grey40")
)

panel_a <- ggplot(regime_traj, aes(x = Day, y = eggs_per_female, color = Regime)) +
  boundary_annotation +
  geom_line() +
  geom_point(size = 0.9) +
  scale_color_manual(values = regime_fill) +
  labs(title = "Daily fecundity by regime",
       x = "Day", y = "Eggs per female per day", color = "Selection") +
  theme_bw()

# Panel B: daily fecundity trajectory by selection regime x ancestry.
regime_anc_traj <- daily_pop_df %>%
  group_by(Day, Regime, Ancestry) %>%
  summarise(eggs_per_female = mean(eggs_per_female, na.rm = TRUE), .groups = "drop")

# In-panel key for the line type (ancestry); the shared figure legend cannot
# carry it, since common.legend strips per-panel guides.
b_key_y <- max(regime_anc_traj$eggs_per_female, na.rm = TRUE)

panel_b <- ggplot(regime_anc_traj,
                  aes(x = Day, y = eggs_per_female, color = Regime, linetype = Ancestry)) +
  boundary_annotation +
  geom_line() +
  annotate("segment", x = 43, xend = 48, y = b_key_y, yend = b_key_y, color = "grey30") +
  annotate("text", x = 49, y = b_key_y, label = "B-derived",
           hjust = 0, vjust = 0.5, size = 2.6, color = "grey30") +
  annotate("segment", x = 43, xend = 48, y = 0.9 * b_key_y, yend = 0.9 * b_key_y,
           linetype = "dashed", color = "grey30") +
  annotate("text", x = 49, y = 0.9 * b_key_y, label = "BO-derived",
           hjust = 0, vjust = 0.5, size = 2.6, color = "grey30") +
  scale_color_manual(values = regime_fill) +
  labs(title = "Daily fecundity by ancestry",
       x = "Day", y = "Eggs per female per day", color = "Selection", linetype = "Ancestry") +
  theme_bw()

# Panel C: lifetime total fecundity per female.
panel_c <- ggplot(total_df, aes(x = Regime, y = total_per_female, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = regime_fill) +
  scale_x_discrete(labels = regime_x_labels) +
  theme_bw() +
  labs(title = "Lifetime fecundity", x = NULL, y = "Total eggs per female") +
  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("B-type", "O-type")),
                     label = "p.signif", method = "t.test")

# Panel D: early vs late daily fecundity per female.
panel_d <- ggplot(window_df, aes(x = Regime, y = eggs_per_female, fill = Regime)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(shape = Ancestry), width = 0.15, alpha = 0.4, size = 1, color = "black") +
  scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
  scale_fill_manual(values = regime_fill) +
  scale_x_discrete(labels = regime_x_labels) +
  facet_wrap(~ Window) +
  theme_bw() +
  labs(title = "Early vs late fecundity", x = NULL, y = "Eggs per female per day") +
  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("B-type", "O-type")),
                     label = "p.signif", method = "t.test")

# Body-size panels (E-F): fecundity vs. female body weight (Gen 22) matched to
# each population. Within-regime slopes (dashed) are flat - body size does not
# track fecundity once selection regime is fixed. The covariate (ANCOVA) test
# itself lives in 13_fecundity_body_size_ancova.R.
weight_file <- "data/phenomics_data/Dry and Wet Weight Gen 22.xlsx"
female_weight_df <- read_excel(weight_file, na = "NA") %>%
  mutate(`Sex Replicate` = as.character(`Sex Replicate`)) %>%
  group_by(`Population Replicates`, Sex) %>%
  summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(
    wet_weight = `Tube and wet flies (mg)` - `Tube (mg)`,
    Sex = if_else(grepl("F", Sex), "Female", "Male")
  ) %>%
  filter(Sex == "Female") %>%
  transmute(Population = `Population Replicates`, female_weight = wet_weight)

fecundity_size_df <- rate_df %>%
  select(Population, Regime, Ancestry, rate = eggs_per_female) %>%
  left_join(select(total_df, Population, total = total_per_female), by = "Population") %>%
  left_join(window_df %>%
              mutate(w = if_else(grepl("Early", Window), "rate_early", "rate_late")) %>%
              select(Population, w, eggs_per_female) %>%
              pivot_wider(names_from = w, values_from = eggs_per_female),
            by = "Population") %>%
  left_join(female_weight_df, by = "Population")

make_scatter <- function(yvar, ylab, title) {
  ggplot(fecundity_size_df, aes(x = female_weight, y = .data[[yvar]], color = Regime)) +
    geom_smooth(method = "lm", se = FALSE, linetype = "dashed", linewidth = 0.5) +
    geom_point(aes(shape = Ancestry), size = 2) +
    scale_color_manual(values = regime_fill) +
    scale_shape_manual(values = c("BO" = 16, "B" = 15)) +
    labs(title = title, x = "Female wet weight (mg)", y = ylab) +
    theme_bw()
}

panel_e <- make_scatter("total", "Total eggs per female", "Lifetime fecundity vs. body size")
panel_f <- make_scatter("rate", "Eggs per female per day", "Daily fecundity vs. body size")

# Shared bottom legend carrying both Selection (regime, colour) and Ancestry
# (shape), built from a single plot mapping both aesthetics.
fecundity_legend <- ggpubr::get_legend(
  ggplot(fecundity_size_df,
         aes(x = female_weight, y = total, color = Regime, shape = Ancestry)) +
    geom_point(size = 2) +
    scale_color_manual(values = regime_fill, name = "Selection") +
    scale_shape_manual(values = c("BO" = 16, "B" = 15), name = "Ancestry") +
    theme_bw() +
    theme(legend.position = "bottom"),
  position = "bottom"
)

# Supplementary Figure 5: fecundity trajectories and windows (A-D) plus the
# body-size relationships (E-F).
set.seed(1)  # jitter
supp_fig5 <- ggarrange(panel_a, panel_b, panel_c, panel_d, panel_e, panel_f,
                      labels = c("A", "B", "C", "D", "E", "F"),
                      common.legend = TRUE, legend = "bottom",
                      legend.grob = fecundity_legend,
                      ncol = 2, nrow = 3)

# Written only when this script is run directly, not when it is sourced.
if (sys.nframe() == 0L) {
  ggsave("results/figures/supplementary_figure5.jpeg",
         plot = supp_fig5,
         width = 8.5, height = 11, units = "in", dpi = 600)
}


# Statistical analysis (linear models on population means) --------------------

# Mean daily fecundity per female.
lm_fit_fecundity <- lm(eggs_per_female ~ Regime * Ancestry, data = rate_df)
summary(lm_fit_fecundity)
confint(lm_fit_fecundity)

# Lifetime total fecundity per female.
lm_fit_fecundity_total <- lm(total_per_female ~ Regime * Ancestry, data = total_df)
summary(lm_fit_fecundity_total)

# Early and late daily fecundity per female.
lm_fit_fecundity_early <- lm(eggs_per_female ~ Regime * Ancestry,
                             data = filter(window_df, Window == "Early (days 1-21)"))
summary(lm_fit_fecundity_early)

lm_fit_fecundity_late <- lm(eggs_per_female ~ Regime * Ancestry,
                            data = filter(window_df, Window == "Late (days 22+)"))
summary(lm_fit_fecundity_late)
