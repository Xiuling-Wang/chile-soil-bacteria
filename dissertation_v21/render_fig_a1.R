#!/usr/bin/env Rscript
# Thesis V13 Figure A1 (soil chemical properties by depth; published Fig. S1, thesis redraw of V42), Claude 2026-11-27.
# Values: the 960 group means plotted in V42 and verified there against the archived vector Fig. S1
# (A1_final_plotted_values.csv).
# Same panels, order, colours, scales and sizes as the V42 figure (script/v42_fig_A1.R). Readability changes only:
#   - no panel titles: each panel's x-axis title already names the variable, with its unit;
#   - depth labels only in the left column (tick marks kept in every panel);
#   - "Moisture (%)" and "C:N", as in the text.
# Run from the thesis root. Output: XW_thesis/figures/V13_2026-11-27/Figure_A1.{pdf,png}.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggtext) })
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))  # gridtext needs UTF-8 for µ
stopifnot(l10n_info()[["UTF-8"]])
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2])) {
  stop("Expected <study-input-root> <new-output-dir>.", call. = FALSE)
}
src <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
dir.create(out, recursive = TRUE)
pts <- read.csv(src, na.strings = "")  # "NA" is Nahuelbuta, not a missing value
stopifnot(nrow(pts) == 960L, !anyNA(pts$value), setequal(unique(pts$site), c("AZ", "SG", "LC", "NA")))
pal <- c(AZ = "#E41A1C", SG = "#377EB8", LC = "#4DAF4A", "NA" = "#984EA3")
pts$site <- factor(pts$site, levels = names(pal))
depth_levels <- c("180-200", "160-180", "140-160", "120-140", "100-120", "80-100", "60-80", "40-60", "20-40", "10-20", "5-10", "0-5")
pts$depth <- factor(pts$depth, levels = depth_levels)
sub <- function(base, s, suffix = "") paste0(base, '<sub style="font-size:6.6pt">', s, "</sub>", suffix)
xlabs <- c("pH", "Moisture (%)", "Conductivity (µS)", "C (%)", "N (%)", "C:N",
           sub("Fe", "ox", " (%)"), sub("Fe", "p", " (%)"), sub("Fe", "d", " (%)"),
           sub("Mn", "ox", " (%)"), sub("Mn", "p", " (%)"), sub("Mn", "d", " (%)"),
           sub("Al", "ox", " (%)"), sub("Al", "p", " (%)"), sub("Si", "ox", " (%)"),
           sub("P", "o", " (mg/kg)"), sub("P", "i", " (mg/kg)"), sub("P", "t", " (mg/kg)"),
           sub("NH", "4", "-N (mg/kg)"), sub("NO", "3", "-N (mg/kg)"))
plots <- lapply(1:20, function(i) {
  d <- pts[pts$panel == i, ]; d <- d[order(d$site, d$depth), ]
  left <- i %% 5 == 1
  p <- ggplot(d, aes(value, depth, color = site, group = site)) +
    geom_path(linewidth = .22) + geom_point(size = 1.25, stroke = 0) +
    scale_color_manual(values = pal, drop = FALSE) +
    scale_y_discrete(labels = function(x) gsub("-", "–", x), drop = FALSE, expand = expansion(add = .55)) +
    scale_x_continuous(breaks = function(x) {  # as V42
      b <- pretty(x, n = 3); b <- b[b >= x[1] & b <= x[2]]
      if (i %in% c(11, 12) && length(b) > 2) b <- b[c(1, length(b))] else if (length(b) > 3) b <- b[unique(round(seq(1, length(b), length.out = 3)))]
      b }, expand = expansion(mult = .055)) +
    labs(title = NULL, x = xlabs[i], y = if (left) "Depth (cm)" else NULL, color = NULL) +
    theme_classic(base_size = 7.2, base_family = "Arial") +
    theme(axis.text = element_text(size = 6.5, color = "black"),
          axis.text.y = if (left) element_text(size = 6.5, color = "black") else element_blank(),
          axis.ticks = element_line(linewidth = .2), axis.ticks.length = grid::unit(1.5, "pt"),
          axis.line = element_blank(),
          panel.border = element_rect(color = "#555555", fill = NA, linewidth = .28),
          axis.title.x = element_markdown(size = 7.5, margin = margin(t = 3)),
          axis.title.y = element_text(size = 7.2, margin = margin(r = 2)),
          legend.text = element_text(size = 8), legend.key.width = grid::unit(17, "pt"),
          legend.key.height = grid::unit(9, "pt"), legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(4, 5, 6, 3), legend.position = "top") +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 1.5, linewidth = .3)))
  b <- ggplot_build(p)$data[[2]]
  stopifnot(identical(sort(b$x), sort(d$value)), nrow(b) == 48)  # every plotted value is a source value
  p
})
fig <- wrap_plots(c(list(guide_area()), plots), design = "AAAAA\nBCDEF\nGHIJK\nLMNOP\nQRSTU",
                  heights = c(.13, 1, 1, 1, 1), guides = "collect") & theme(legend.position = "top")
cairo_pdf(file.path(out, "Figure_A1.pdf"), width = 6.27, height = 7.2, bg = "white"); print(fig); invisible(dev.off())
ragg::agg_png(file.path(out, "Figure_A1.png"), width = 3762, height = 4320, units = "px", res = 600, background = "white")
print(fig); invisible(dev.off())
cat("Figure A1: 20 panels, 960 values from", src, "\n")
