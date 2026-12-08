# 02_pca.R
# Purpose: PCA of allele frequencies across all samples (Figure 3) and k-means
#          clustering of the same samples (Supplementary Figure 3).
# Inputs:  data/processed/processed_snps_treatments.rds  (01_prepare_snp_tables.R)
# Outputs: results/figures/figure3.jpeg
#          results/figures/supplementary_figure3.jpeg
# Run:     Rscript scripts/genomics/02_pca.R

source("scripts/utils.R")

library(ggplot2)
library(dplyr)
library(stringr)
library(ggpubr)


snp_table <- readRDS("data/processed/processed_snps_treatments.rds")
freq <- GetFreq(snp_table)

pca_df <- t(as.matrix(freq)) # Transpose the data frame to fit prcomp standard
pca <- prcomp(pca_df)

pca_data <- data.frame(sample=gsub("alt_|N_", "", colnames(freq)),
                       X = pca$x[,1],
                       Y = pca$x[,2],
                       Z = pca$x[,3],
                       row.names = NULL) # Select first three Principal Components

pca_data$Population <- factor(gsub("([A-Za-z]+)_rep.._(gen..)", "\\1_\\2", pca_data$sample))
pca_data$variance <- pca$sdev^2
pca_data$variance_percentage <- round(pca_data$variance / sum(pca_data$variance)*100, 2)

set.seed(123456)
clustering_result <- kmeans(pca_df, centers = 3, nstart = 25)
pca_data$Cluster <- as.factor(clustering_result$cluster)

pca_data$Generation <- ifelse(grepl("_gen01$", pca_data$sample), "1", "20|56")

pca_data$Treatment <- gsub("_gen[0-9]+$", "", pca_data$Population)

# Central palette so panel 1, panel 2, and the kmeans-grid panels stay consistent.
treatment_order  <- c("OBO", "OB", "nBO", "nB")
treatment_colors <- c("OBO" = "#003F88", "OB" = "#4F9DF2", "nBO" = "#8E0000", "nB" = "#FF3B30")

pca_plot <- ggplot(
  data = pca_data,
  aes(
    x=X,
    y=Y,
    color = Treatment,
    shape = Generation)) +
  geom_point(size=3, alpha=0.75) +
  xlab(paste0("PC1 - ", as.character(pca_data$variance_percentage[1]), "%")) +
  ylab(paste0("PC2 - ", as.character(pca_data$variance_percentage[2]), "%")) +
  scale_color_manual(values = treatment_colors, breaks = treatment_order) +
  theme_bw() +
  stat_ellipse(aes(group = Cluster), level=0.95, linetype = 2)

# Panel B: PC1 by generation
pca_data <- pca_data %>%
  mutate(Treatment_Rep = str_split_fixed(sample, "_", 3)[,1:2] %>%
           apply(1, paste, collapse = "_"))

pc1 <- ggplot(pca_data, aes(x = Generation, y = X, group = Treatment_Rep, color = Treatment)) +
  geom_line(alpha = 0.7) +
  geom_point(size = 2) +
  scale_color_manual(
    values = treatment_colors,
    breaks = treatment_order,
    name = "Treatment"
  ) +
  theme_bw() +
  labs(
    x = "Generations", y = paste0("PC1 - ", as.character(pca_data$variance_percentage[1]), "%")
  )  +
  theme(
    legend.position = "none"
  )


pca_combined <- ggarrange(
  pca_plot,
  pc1,
  ncol = 2,
  nrow = 1,
  labels = c("A", "B"),
  common.legend = TRUE,
  legend = "right"
)

ggsave(
  filename = "results/figures/figure3.jpeg",
  plot = pca_combined,
  width = 10,
  height = 5,
  dpi = 300
)


# Multi-panel kmeans comparison. Same PCA layout in every panel; only the
# cluster assignment changes. Each k is the grouping expected if a non-selection
# design factor structured genome-wide variation:
#   k = 2  -- ancestry (BO vs B), or generation (founders vs evolved)
#   k = 4  -- one cluster per treatment (OBO, OB, nBO, nB)
#   k = 8  -- treatment x generation (the eight design cells)

BuildKmeansPanel <- function(k, pca_df, pca_data, palette, order) {
  set.seed(123456)
  km <- kmeans(pca_df, centers = k, nstart = 25)
  pca_data$Cluster <- factor(km$cluster)

  # k-means runs on the full frequency matrix, not on the PC scores. Centroids
  # are drawn in PC1/PC2 space; spokes join each sample to its centroid.
  centroids <- pca_data %>%
    group_by(Cluster) %>%
    summarise(cx = mean(X), cy = mean(Y), .groups = "drop")

  pca_data_spoke <- pca_data %>%
    left_join(centroids, by = "Cluster")

  ggplot(pca_data_spoke, aes(x = X, y = Y)) +
    geom_segment(aes(xend = cx, yend = cy, group = Cluster),
                 color = "grey50", alpha = 0.5, linewidth = 0.3) +
    geom_point(data = centroids,
               aes(x = cx, y = cy),
               inherit.aes = FALSE,
               shape = 4, size = 3, stroke = 0.9, color = "black") +
    geom_text(data = centroids,
              aes(x = cx, y = cy, label = Cluster),
              inherit.aes = FALSE,
              nudge_x = 0, nudge_y = 0,
              hjust = -0.4, vjust = -0.4,
              size = 3, color = "black") +
    geom_point(aes(color = Treatment, shape = Generation),
               size = 2.5, alpha = 0.85) +
    xlab(paste0("PC1 - ", as.character(pca_data$variance_percentage[1]), "%")) +
    ylab(paste0("PC2 - ", as.character(pca_data$variance_percentage[2]), "%")) +
    scale_color_manual(values = palette, breaks = order) +
    ggtitle(paste0("k = ", k)) +
    theme_bw()
}

kmeans_grid <- ggarrange(
  BuildKmeansPanel(2, pca_df, pca_data, treatment_colors, treatment_order),
  BuildKmeansPanel(4, pca_df, pca_data, treatment_colors, treatment_order),
  BuildKmeansPanel(8, pca_df, pca_data, treatment_colors, treatment_order),
  ncol = 3,
  nrow = 1,
  labels = c("A", "B", "C"),
  common.legend = TRUE,
  legend = "right"
)

ggsave(
  filename = "results/figures/supplementary_figure3.jpeg",
  plot = kmeans_grid,
  width = 15,
  height = 5,
  dpi = 300
)
