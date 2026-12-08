#!/usr/bin/env Rscript
# 11_manhattan_lifespan_immune.R
#
# Supplementary Figure 7. O-vs-O Manhattan plot highlighting the significant
# genes (FWER 0.05) that are annotated to either of two GO Biological Process terms:
#
#   GO:0006955  immune response       ("immune")
#   GO:0008340  determination of adult lifespan ("longevity")
#
# A gene annotated to both terms is its own group ("both"). SNPs within +/-5 kb
# of a group's genes are coloured by group (three colours); everything else is
# the grey background scan. Each highlighted gene is labelled at its summit SNP.
# Permutation FWER thresholds are drawn for reference. The gene-to-term
# classification is taken from 10_lifespan_immune_genes.R.
#
# Inputs:
#   results/cmh/all_cmh.rds
#   results/permutations/permutation_OvsO.tsv
#   results/go_intersections/lifespan_immune_genes_OvsO.tsv     (10_lifespan_immune_genes.R)
# Output:
#   results/figures/supplementary_figure7.jpeg
#
# Run: Rscript scripts/genomics/11_manhattan_lifespan_immune.R

source("scripts/utils.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(ggnewscale)
  library(TxDb.Dmelanogaster.UCSC.dm6.ensGene)
  library(GenomicRanges)
})

WINDOW <- 5000

GROUP_COL <- c("immune"    = "#D95F02",
               "longevity" = "#1B9E77",
               "both"      = "#7570B3")
GROUP_LAB <- c("immune"    = "Immune response",
               "longevity" = "Determination of adult lifespan",
               "both"      = "Both")

# --- 1. Scan + thresholds ----------------------------------------------------
all_cmh   <- readRDS("results/cmh/all_cmh.rds")
perm_null <- ReadPermNull("results/permutations/permutation_OvsO.tsv")
all_cmh$Y <- SafeNegLog10(all_cmh$o20_vs_o01)

perm_palette <- c("10%"="gold","5%"="orange","1%"="red","0.1%"="darkred")
thr_df <- data.frame(
  threshold = as.numeric(quantile(perm_null, c(0.90,0.95,0.99,0.999), type = 1)),
  label     = factor(names(perm_palette), levels = names(perm_palette)))

# --- 2. Significant immune / longevity genes ------------------------------
go <- read.table("results/go_intersections/lifespan_immune_genes_OvsO.tsv",
                 header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                 quote = "", comment.char = "")
# "lifespan" is shown as "longevity" in the figure.
go$group <- ifelse(go$category == "lifespan", "longevity", go$category)
message(sprintf("[11] %d genes: %d immune, %d longevity, %d both",
                nrow(go), sum(go$group=="immune"),
                sum(go$group=="longevity"), sum(go$group=="both")))

# --- 3. Gene ranges (+/-WINDOW), keyed by FlyBase ID ------------------------
g <- suppressMessages(genes(TxDb.Dmelanogaster.UCSC.dm6.ensGene))
saved <- names(g)
seqlevels(g) <- sub("^chr", "", seqlevels(g))
ranges(g) <- IRanges(pmax(1, start(g) - WINDOW), end(g) + WINDOW)
names(g) <- saved
g <- g[names(g) %in% go$gene_id]

snp_gr <- GRanges(all_cmh$CHROM, IRanges(all_cmh$POS, width = 1))

# --- 4. Per-SNP group via the in_immune / in_lifespan indicators ------------
# A SNP is "immune"/"longevity" if it falls near a gene carrying that term, and
# "both" if it falls near both kinds (whether one gene annotated to both or two
# co-located genes). Built from the indicator columns so co-location resolves.
imm_fb  <- go$gene_id[go$in_immune   == 1]
life_fb <- go$gene_id[go$in_lifespan == 1]
all_cmh$near_imm  <- overlapsAny(snp_gr, g[names(g) %in% imm_fb])
all_cmh$near_life <- overlapsAny(snp_gr, g[names(g) %in% life_fb])
all_cmh$group <- ifelse(all_cmh$near_imm & all_cmh$near_life, "both",
                 ifelse(all_cmh$near_imm, "immune",
                 ifelse(all_cmh$near_life, "longevity", NA_character_)))
all_cmh$group <- factor(all_cmh$group, levels = names(GROUP_COL))

# --- 5. Per-gene label point (summit SNP within the gene window) ------------
LabelPoint <- function(fb, grp) {
  hits <- which(overlapsAny(snp_gr, g[names(g) == fb]))
  if (!length(hits)) return(NULL)
  top <- hits[which.max(all_cmh$Y[hits])]
  data.frame(ABS_POS = all_cmh$ABS_POS[top], Y = all_cmh$Y[top],
             label = go$symbol[go$gene_id == fb][1], group = grp,
             stringsAsFactors = FALSE)
}
labels <- do.call(rbind, Map(LabelPoint, go$gene_id, go$group))
labels$group <- factor(labels$group, levels = names(GROUP_COL))

# --- 6. Scaffolding ----------------------------------------------------------
ChromMidpoint <- function(chrom) {
  pos <- all_cmh$ABS_POS[all_cmh$CHROM == chrom]
  (min(pos) + max(pos)) / 2
}
axis_set   <- vapply(c("2L","2R","3L","3R","X"), ChromMidpoint, numeric(1))
chrom_grey <- setNames(rep(c("grey80","grey65"), length.out = 5),
                       c("2L","2R","3L","3R","X"))
all_cmh$bg_grey <- chrom_grey[all_cmh$CHROM]

bg  <- all_cmh[is.na(all_cmh$group), ]
hl  <- all_cmh[!is.na(all_cmh$group), ]

# --- 7. Plot -----------------------------------------------------------------
p <- ggplot() +
  geom_point(data = bg, aes(ABS_POS, Y),
             color = bg$bg_grey, alpha = 0.5, size = 0.6) +
  # FWER permutation thresholds, mapped through their own colour scale so they
  # carry a legend (lines drawn at the 10/5/1/0.1% upper-tail quantiles).
  geom_hline(data = thr_df, aes(yintercept = threshold, color = label),
             linewidth = 0.4) +
  scale_color_manual(values = perm_palette, breaks = levels(thr_df$label),
                     name = "FWER threshold",
                     guide = guide_legend(order = 2)) +
  ggnewscale::new_scale_color() +
  geom_point(data = hl, aes(ABS_POS, Y, color = group), size = 1.0) +
  geom_point(data = labels, aes(ABS_POS, Y, color = group), size = 1.8) +
  ggrepel::geom_text_repel(
    data = labels, aes(ABS_POS, Y, label = label, color = group),
    fontface = "italic", size = 2.6, segment.colour = "grey55",
    segment.size = 0.25, min.segment.length = 0, box.padding = 0.32,
    point.padding = 0.15, max.overlaps = Inf, seed = 1,
    nudge_y = 320 - labels$Y, direction = "both",
    force = 4, force_pull = 0.15, ylim = c(255, 345)) +
  scale_color_manual(values = GROUP_COL, labels = GROUP_LAB, name = NULL,
                     drop = FALSE,
                     guide = guide_legend(
                       order = 1,
                       override.aes = list(size = 3, label = ""))) +
  scale_x_continuous(breaks = axis_set, labels = names(axis_set)) +
  ylim(0, 345) +
  labs(x = NULL, y = expression(paste("-log"["10"], "(p-value)")),
       title = expression(paste("O"["1-10"],
               " generation 20 vs. O"["1-10"], " generation 1"))) +
  theme_bw() +
  theme(legend.position = "bottom", plot.title = element_text(size = 11))

ggsave("results/figures/supplementary_figure7.jpeg", plot = p,
       width = 16, height = 8, units = "in", dpi = 600)
message("[11] Wrote results/figures/supplementary_figure7.jpeg")
