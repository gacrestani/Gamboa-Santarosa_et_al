#!/usr/bin/env Rscript
# 20_interactive_manhattan.R
# Purpose: Interactive Manhattan plots (ggiraph) of the three CMH comparisons,
#          as HTML pages for the project website. Hovering a SNP shows position,
#          gene and -log10(p); clicking it opens its allele-frequency trajectory
#          in a panel below the plot (detail.js).
# Inputs:  results/cmh/all_cmh.rds                             (03_cmh_tests.R)
#          results/permutations/permutation_{OvsO,OvsB,BvsB}.tsv  (04_permutation_null.R)
#          results/interactive/snp_meta.rds                    (19_interactive_trajectory_data.R)
#          scripts/genomics/interactive_assets/detail.{js,css}
# Outputs: results/interactive_manhattan/{OvsO_CMH,OvsB_CMH,BvsB_CMH}.html,
#          preview_<name>.png and lib/
# Run:     Rscript scripts/genomics/20_interactive_manhattan.R
#          (after 19_interactive_trajectory_data.R)
#
#   OvsO_CMH.html   O generation 20 vs O generation 1
#                   blue points; black if also FWER 0.05 in O vs B
#   OvsB_CMH.html   O generation 20 vs B generation 56
#                   black points; blue if also FWER 0.05 in O vs O
#   BvsB_CMH.html   B generation 56 vs B generation 1
#                   red points; clickable = any SNP with -log10(p) >= 30
#
# Points above the FWER 0.05 threshold of the test are clickable vector points;
# points above FWER 0.01 are asterisks. The non-significant background (grey,
# alternating by chromosome arm) is one embedded raster, which keeps the HTML
# small. Thresholds are the 1 - alpha quantile (type 1) of the permutation null
# of the genome-wide maximum -log10(p).
#
# The website is the content of results/interactive_manhattan/ served under
# interactive_manhattan/, next to interactive_assets/index.html.

source("scripts/utils.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggiraph)
  library(ragg)
  library(htmlwidgets)
})

# --- parameters -------------------------------------------------------------
OUT_DIR <- "results/interactive_manhattan"
ARMS    <- c("2L", "2R", "3L", "3R", "X")
BVB_HOVER <- 30           # B-vs-B hover bar, on the -log10p scale
RAST_W  <- 2400L          # background raster width  (px)
RAST_H  <- 900L           # background raster height (px)
set.seed(1)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PERM <- list(
  OvsO = "results/permutations/permutation_OvsO.tsv",
  OvsB = "results/permutations/permutation_OvsB.tsv",
  BvsB = "results/permutations/permutation_BvsB.tsv"
)

# --- inputs -----------------------------------------------------------------
all_cmh <- readRDS("results/cmh/all_cmh.rds")
stopifnot(all(all_cmh$CHROM %in% ARMS))

# key -> gene map for hover tooltips (19_interactive_trajectory_data.R)
gene_map <- readRDS("results/interactive/snp_meta.rds")
GENE <- setNames(gene_map$gene, gene_map$key)

# --- thresholds & membership ------------------------------------------------
NL <- function(p) -log10(p)                       # Inf for p == 0, NA for NA

Thr <- function(key, alpha) {                     # -log10p FWER cut
  as.numeric(quantile(ReadPermNull(PERM[[key]]), probs = 1 - alpha, type = 1))
}

# p = 0 values are dropped, as in 06_annotate_snps.R, so these sets equal the
# significant_snps_* tables.
SigMask <- function(p, thr_log) {
  v <- NL(p)
  is.finite(v) & v >= thr_log
}

OvsO05 <- SigMask(all_cmh$o20_vs_o01, Thr("OvsO", 0.05))
OvsO01 <- SigMask(all_cmh$o20_vs_o01, Thr("OvsO", 0.01))
OvsB05 <- SigMask(all_cmh$o20_vs_b56, Thr("OvsB", 0.05))
OvsB01 <- SigMask(all_cmh$o20_vs_b56, Thr("OvsB", 0.01))

# --- plot builder -----------------------------------------------------------
# pvals : raw p-values for the panel (length nrow(all_cmh))
# hover : logical, points to render as interactive (tooltip)
# star  : logical, points to draw as asterisks (subset of hover)
# colors: per-row highlight color (used only on hover points)
# legend_colors: named character vector, color -> label, defining the bottom
#   colour legend (order preserved). An asterisk entry ("also significant at
#   FWER 0.01") is added automatically.
MakePlot <- function(pvals, hover, star, colors, legend_colors, title, page_title, outfile) {
  y  <- NL(pvals)
  ok <- is.finite(y)                               # drop p==0 (Inf) and NA
  hover <- hover & ok
  star  <- star  & hover

  df <- data.frame(
    ABS_POS = all_cmh$ABS_POS, CHROM = all_cmh$CHROM, POS = all_cmh$POS,
    y = y, hover = hover, star = star, col = colors,
    stringsAsFactors = FALSE
  )[ok, ]

  xr   <- range(df$ABS_POS)
  xlim <- c(xr[1] - diff(xr) * 0.005, xr[2] + diff(xr) * 0.005)
  ylim <- c(0, max(df$y) * 1.03)
  axis_set <- vapply(ARMS, function(c) {
    p <- df$ABS_POS[df$CHROM == c]; (min(p) + max(p)) / 2
  }, numeric(1))

  # --- background -> transparent raster (full density, one embedded image) ---
  bg <- df[!df$hover, ]
  bg$col <- ifelse(match(bg$CHROM, ARMS) %% 2 == 0, "grey78", "grey55")
  bg_plot <- ggplot(bg, aes(ABS_POS, y, color = col)) +
    geom_point(size = 0.35, alpha = 0.5) +
    scale_color_identity() +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0),
          panel.background = element_blank(), plot.background = element_blank())
  png_path <- tempfile(fileext = ".png")
  agg_png(png_path, width = RAST_W, height = RAST_H, units = "px",
          background = "transparent")
  print(bg_plot)
  dev.off()
  bg_raster <- grDevices::as.raster(png::readPNG(png_path))
  unlink(png_path)

  # --- highlight (interactive vector layer) ---------------------------------
  # Hover -> small text tooltip; click -> SNPDetail.show() renders the SNP's
  # interactive allele-frequency trajectory (detail.js) from window.SNP_TRAJ.
  hl <- df[df$hover, ]
  hl$key  <- paste(hl$CHROM, hl$POS, sep = ":")
  hl$gene <- GENE[hl$key]; hl$gene[is.na(hl$gene) | hl$gene == ""] <- "(intergenic)"
  hl$tip  <- sprintf(
    paste0("<b>%s:%s</b><br/><i>%s</i><br/>-log10p = %.1f",
           "<br/><span style='color:#777'>click for trajectory</span>"),
    hl$CHROM, format(hl$POS, big.mark = ",", scientific = FALSE, trim = TRUE),
    hl$gene, hl$y)
  # No string literal in the handler: ggiraph rewrites inner quotes to curly
  # quotes (invalid JS). Read the key from the element's data-id instead.
  hl$onc <- "SNPDetail.showEl(this)"
  hl$did <- hl$key
  hl$shp <- ifelse(hl$star, 8L, 16L)   # asterisk for FWER 0.01, else filled dot
  hl$sz  <- ifelse(hl$star, 1.5, 1.1)
  hl <- hl[order(hl$star), ]           # draw asterisks on top

  p <- ggplot() +
    annotation_raster(bg_raster, xmin = xlim[1], xmax = xlim[2],
                      ymin = ylim[1], ymax = ylim[2], interpolate = TRUE) +
    geom_point_interactive(
      data = hl,
      aes(ABS_POS, y, color = col, shape = shp, size = sz,
          tooltip = tip, onclick = onc, data_id = did),
      stroke = 0.6, alpha = 0.9) +
    scale_color_identity(
      name = NULL, breaks = names(legend_colors), labels = unname(legend_colors),
      guide = guide_legend(order = 1,
                           override.aes = list(shape = 16, size = 2.6))) +
    scale_shape_identity(
      name = NULL, breaks = 8L, labels = "also significant at FWER 0.01",
      guide = guide_legend(order = 2,
                           override.aes = list(shape = 8, size = 3,
                                               stroke = 0.7, colour = "grey25"))) +
    scale_size_identity(guide = "none") +
    scale_x_continuous(breaks = axis_set, labels = names(axis_set)) +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(x = NULL, y = "-log10(p)", title = title) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom", legend.box = "horizontal",
          legend.margin = margin(t = 1, b = 1),
          legend.text = element_text(size = 9))

  # static preview (for quick view / alignment check)
  preview <- file.path(OUT_DIR, sub("\\.html$", ".png", paste0("preview_", basename(outfile))))
  ggsave(preview, p, width = 12, height = 4.8, dpi = 150, device = agg_png)

  g <- girafe(
    ggobj = p, width_svg = 12, height_svg = 4.8,
    options = list(
      opts_tooltip(
        css = paste0("padding:6px 8px;background:#fff;border:1px solid #888;",
                     "border-radius:4px;box-shadow:0 2px 8px rgba(0,0,0,.3);",
                     "font:12px/1.35 -apple-system,Segoe UI,Roboto,sans-serif;color:#222;"),
        offx = 14, offy = 14, use_fill = FALSE),
      opts_hover(css = "fill:#FFD400;stroke:#000;cursor:pointer;"),
      opts_zoom(min = 1, max = 12),
      opts_toolbar(saveaspng = FALSE)
    )
  )
  # Drop the bundled Liberation font files (~8 MB of base64 ttf/woff). Text
  # falls back to the viewer's system sans-serif, visually near-identical.
  g$dependencies <- Filter(function(d) !grepl("^liberation", d$name),
                           g$dependencies)
  # Load the shared detail-panel assets (served from lib/traj/, beside the HTML).
  g <- htmlwidgets::appendContent(
    g,
    htmltools::tags$link(rel = "stylesheet", href = "lib/traj/detail.css"),
    htmltools::tags$script(src = "lib/traj/trajectories.js"),
    htmltools::tags$script(src = "lib/traj/detail.js"))
  # Not self-contained: the pages share one lib/ directory.
  saveWidget(g, file = outfile, selfcontained = FALSE, libdir = "lib",
             title = page_title)

  message(sprintf("[20] %-16s hover=%d  asterisk=%d  bg_raster=%d pts  -> %s",
                  basename(outfile), nrow(hl), sum(hl$star), nrow(bg), outfile))
  invisible(NULL)
}

# --- 1. O vs O (CMH) --------------------------------------------------------
MakePlot(
  pvals    = all_cmh$o20_vs_o01,
  hover    = OvsO05, star = OvsO01,
  colors   = ifelse(OvsB05, "black", "blue"),
  legend_colors = c(blue  = "O vs O (FWER 0.05)",
                    black = "also significant in O vs B"),
  title    = expression("CMH -" ~ O["1-10"] ~ "generation 01 to" ~ O["1-10"] ~ "generation 20"),
  page_title = "CMH - O1-10 generation 01 to O1-10 generation 20",
  outfile  = file.path(OUT_DIR, "OvsO_CMH.html")
)

# --- 2. O vs B (CMH) --------------------------------------------------------
MakePlot(
  pvals    = all_cmh$o20_vs_b56,
  hover    = OvsB05, star = OvsB01,
  colors   = ifelse(OvsO05, "blue", "black"),
  legend_colors = c(black = "O vs B (FWER 0.05)",
                    blue  = "also significant in O vs O"),
  title    = expression("CMH -" ~ O["1-10"] ~ "generation 20 to" ~ B["1-10"] ~ "generation 56"),
  page_title = "CMH - O1-10 generation 20 to B1-10 generation 56",
  outfile  = file.path(OUT_DIR, "OvsB_CMH.html")
)

# --- 3. B vs B (CMH) --------------------------------------------------------
MakePlot(
  pvals    = all_cmh$b56_vs_b01,
  hover    = SigMask(all_cmh$b56_vs_b01, BVB_HOVER),
  star     = SigMask(all_cmh$b56_vs_b01, Thr("BvsB", 0.01)),
  colors   = rep("red", nrow(all_cmh)),
  legend_colors = c(red = "B vs B (-log10p >= 30)"),
  title    = expression("CMH -" ~ B["1-10"] ~ "generation 01 to" ~ B["1-10"] ~ "generation 56"),
  page_title = "CMH - B1-10 generation 01 to B1-10 generation 56",
  outfile  = file.path(OUT_DIR, "BvsB_CMH.html")
)

# --- shared client assets for the detail panel ------------------------------
# saveWidget() has created lib/; copy the detail-panel JS/CSS beside the data
# file (trajectories.js) that 19_interactive_trajectory_data.R wrote there.
traj_dir <- file.path(OUT_DIR, "lib", "traj")
dir.create(traj_dir, recursive = TRUE, showWarnings = FALSE)
ok <- file.copy(c("scripts/genomics/interactive_assets/detail.js",
                  "scripts/genomics/interactive_assets/detail.css"),
                traj_dir, overwrite = TRUE)
stopifnot(all(ok))
if (!file.exists(file.path(traj_dir, "trajectories.js")))
  warning("[20] lib/traj/trajectories.js missing -- run 19_interactive_trajectory_data.R first")

message("[20] done.")
