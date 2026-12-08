# 14_phenotype_pca.R
# Purpose: PCA of the seven female phenotypes across the 20 populations
#          (Supplementary Figure 4). Traits are standardized. Immune defense
#          enters as the death proportion of infected flies.
# Inputs:  the generation 20 and 22 workbooks, through scripts 02 to 08
# Outputs: results/figures/supplementary_figure4.jpeg
#          results/tables/phenotype_pca_scores.csv
#          results/tables/phenotype_pca_loadings.csv
# Run:     Rscript scripts/phenomics/14_phenotype_pca.R

library(tidyverse)
library(ggpubr)
library(ggrepel)

# Each assay script is sourced into its own environment and its calc_df reused.
source_env <- function(script) {
  e <- new.env(parent = globalenv())
  e$ggsave <- function(...) invisible(NULL)
  tryCatch(
    suppressWarnings(suppressMessages(sys.source(script, envir = e, keep.source = FALSE))),
    error = function(err) stop(sprintf("Failed sourcing %s: %s", script, conditionMessage(err)))
  )
  e
}

env <- list(
  lon = source_env("scripts/phenomics/02_longevity_gen20.R"),
  dev = source_env("scripts/phenomics/03_development_time_gen20.R"),
  fec = source_env("scripts/phenomics/04_fecundity_gen20.R"),
  imm = source_env("scripts/phenomics/05_immune_defense_gen22.R"),
  wgt = source_env("scripts/phenomics/06_body_weight_gen22.R"),
  sta = source_env("scripts/phenomics/07_starvation_resistance_gen22.R"),
  des = source_env("scripts/phenomics/08_desiccation_resistance_gen22.R")
)

# trimws guards against stray whitespace in population labels.
dedupe <- function(df) {
  df %>%
    mutate(pop = trimws(as.character(pop))) %>%
    group_by(pop) %>%
    summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
}

lon <- env$lon$calc_df %>% filter(Sex == "Female") %>%
  transmute(pop = Population, longevity = mean_pop_longevity)
dev <- env$dev$calc_df %>% filter(Sex == "Female") %>%
  transmute(pop = Population, dev_time = average)
fec <- env$fec$calc_df %>%
  transmute(pop = Population, fecundity = eggs_per_female)
wgt <- env$wgt$calc_df %>% filter(Sex == "Female") %>%
  transmute(pop = `Population Replicates`, weight = wet_weight)
sta <- env$sta$calc_df %>% filter(Sex == "Female") %>%
  transmute(pop = Population, starvation = avg_survival)
des <- env$des$calc_df %>% filter(Sex == "Female") %>%
  transmute(pop = Population, desiccation = avg_survival)
imm <- env$imm$calc_df %>%
  filter(Sex == "Female", as.character(Infection) == "Infected") %>%
  transmute(pop = Cage, infected_death = death_percentage)

trait_tabs <- map(list(lon, dev, fec, wgt, sta, des, imm), dedupe)
names(trait_tabs) <- c("longevity", "dev_time", "fecundity",
                       "weight", "starvation", "desiccation", "infected_death")

cat("\n-- populations contributed per trait --\n")
walk2(trait_tabs, names(trait_tabs), ~ cat(sprintf("  %-15s n=%d\n", .y, nrow(.x))))

traits <- reduce(trait_tabs, full_join, by = "pop") %>% arrange(pop)
complete <- drop_na(traits)
dropped <- setdiff(traits$pop, complete$pop)
if (length(dropped))
  cat(sprintf("\nDropped (incomplete): %s\n", paste(dropped, collapse = ", ")))
cat(sprintf("\nMatrix for PCA: %d populations x %d traits\n",
            nrow(complete), ncol(complete) - 1))

meta <- complete %>% transmute(
  pop,
  Regime   = if_else(grepl("EB", pop), "O-type", "B-type"),
  Ancestry = if_else(grepl("EBO|CBO", pop), "BO", "B")
)

mat <- as.matrix(complete[, -1])
rownames(mat) <- complete$pop

pca <- prcomp(mat, center = TRUE, scale. = TRUE)
cat("\n-- variance explained --\n"); print(round(summary(pca)$importance, 3))
cat("\n-- loadings (PC1-PC3) --\n"); print(round(pca$rotation[, 1:3], 3))

# Display labels: CB/CBO/EB/EBO -> nB/nBO/OB/OBO (internal pop keys unchanged).
relabel <- function(x) x %>%
  str_replace("^CBO", "nBO") %>%
  str_replace("^EBO", "OBO") %>%
  str_replace("^CB", "nB") %>%
  str_replace("^EB", "OB")

scores <- as_tibble(pca$x, rownames = "pop") %>%
  left_join(meta, by = "pop") %>%
  mutate(label = relabel(pop))
ve <- round(100 * summary(pca)$importance[2, ], 1)
load <- as_tibble(pca$rotation, rownames = "trait")

regime_cols <- c("B-type" = "#E43A3F", "O-type" = "#377EB8")

p_scores <- ggplot(scores, aes(PC1, PC2, color = Regime, shape = Ancestry)) +
  geom_vline(xintercept = 0, linetype = 3, color = "grey70") +
  geom_hline(yintercept = 0, linetype = 3, color = "grey70") +
  geom_point(size = 3, alpha = 0.85) +
  geom_text_repel(aes(label = label), size = 2.3, show.legend = FALSE,
                  max.overlaps = Inf, min.segment.length = 0,
                  box.padding = 0.4, point.padding = 0.2,
                  segment.color = "grey70", segment.size = 0.25, seed = 1) +
  scale_color_manual(values = regime_cols) +
  scale_shape_manual(values = c("BO" = 16, "B" = 15)) +
  labs(title = "Female phenotype PCA",
       x = sprintf("PC1 (%.1f%%)", ve[1]),
       y = sprintf("PC2 (%.1f%%)", ve[2])) +
  theme_bw()

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/supplementary_figure4.jpeg", p_scores,
       width = 6, height = 5, units = "in", dpi = 600)
write_csv(scores, "results/tables/phenotype_pca_scores.csv")
write_csv(load,   "results/tables/phenotype_pca_loadings.csv")
