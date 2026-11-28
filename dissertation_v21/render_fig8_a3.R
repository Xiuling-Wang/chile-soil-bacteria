# Figures 8 and A3 for thesis V9 (Claude, 2026-11-26).
# They are the published Fig. 3 and Fig. S3 of the bacterial article, re-drawn from their original code
# (06_fig03_alpha_diversity.R and 22_figS03_bray_curtis.R) with the published styling, data and
# distance method, and only the changes the author asked for on 11-26:
# - Figure 8: larger, bold site names; larger axis and legend text; larger points with the original alpha-by-depth mapping;
#   no significance marks. The y axes follow the data, so the space that held the marks is gone.
# - Figure A3: larger and bolder site strips; larger axis and legend text; no stars, and no empty space above 1.
# Two small corrections: the boxplot outlier markers, which duplicated jittered points, are not drawn; depth ranges use an
# en dash. Run with a UTF-8 locale.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(vegan); library(reshape2)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2])) {
  stop("Expected <study-input-root> <new-output-dir>.", call. = FALSE)
}
root01 <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
FONT <- "Helvetica"

# ---- Figure 8 (published Fig. 3) -------------------------------------------------------------------------------
alpha <- read.table(file.path(root01, "data/processed/bac_200_9435rarefild/alpha_diversity.txt"),
                    header = TRUE, check.names = FALSE)
env <- read.csv(file.path(root01, "data/raw/env_2024.csv"), header = TRUE, check.names = FALSE)
env <- env[env$sample_id %in% alpha$sample_id, ]
a <- merge(alpha, env, by = "sample_id")
depth_lab <- paste0(c(0, 5, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180), "–",
                    c(5, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200), " cm")
a <- data.frame(site = factor(a$site, levels = c("AZ", "SG", "LC", "NB"), labels = c("AZ", "SG", "LC", "NA")),
                pool = factor(a$dna_type, levels = c("iDNA", "eDNA")),
                depth = factor(a$depth_order, levels = 1:12, labels = depth_lab),
                Shannon = a$Shannon, Simpson = a$Simpson)
stopifnot(nrow(a) == 257, !anyNA(a))
pools <- c(iDNA = "dodgerblue2", eDNA = "darkorange")

alpha_panel <- function(y, ylab) {
  ggplot(a, aes(site, .data[[y]], colour = pool)) +
    geom_boxplot(width = .6, fill = "white", linewidth = .3, outlier.shape = NA, show.legend = FALSE) +
    # as in the published figure, points are dodged by pool and depth within each site (shallow left, deep right)
    geom_point(aes(alpha = depth, group = interaction(pool, depth, lex.order = TRUE)), size = 2.5,
               position = position_jitterdodge(dodge.width = .6, seed = 3)) +
    scale_colour_manual(values = pools, name = "DNA pool") +
    scale_alpha_discrete(name = "Depth") +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 4.2)),
           alpha = guide_legend(order = 2, override.aes = list(size = 4.2))) +
    labs(x = "Sites", y = ylab) +
    theme_grey(base_family = FONT) +
    theme(panel.grid.major = element_line(colour = "gray", linewidth = .2),
          panel.background = element_rect(colour = "black", fill = "transparent", linewidth = .5),
          legend.key = element_rect(fill = "transparent", colour = NA),
          axis.text.x = element_text(size = 23, face = "bold", colour = "black"),
          axis.text.y = element_text(size = 19, colour = "grey20"),
          axis.title = element_text(size = 22, face = "bold"),
          legend.title = element_text(size = 21, face = "bold"),
          legend.text = element_text(size = 18),
          legend.key.height = unit(.30, "in"),
          legend.spacing.y = unit(.12, "in"),
          plot.tag = element_text(size = 30, face = "bold"),
          plot.margin = margin(6, 10, 4, 4))
}
fig8 <- (alpha_panel("Shannon", "Shannon (H)") + guide_area() + alpha_panel("Simpson", "Simpson (1−D)")) +
  plot_layout(guides = "collect", widths = c(1, .30, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(out, "Figure_8.png"), fig8, width = 15.02, height = 6.65, dpi = 220, bg = "white",
       device = ragg::agg_png)

# ---- Figure A3 (published Fig. S3) -----------------------------------------------------------------------------
asv <- read.table(file.path(root01, "data/processed/bac_200_9435rarefild/asv_rare_200.txt"), row.names = 1, header = TRUE)
env2 <- read.csv(file.path(root01, "data/raw/env_2024.csv"), row.names = 1, header = TRUE)
env1 <- env2[rownames(env2) %in% colnames(asv), ]
asv1 <- asv[, colnames(asv) %in% rownames(env1)]
asv2 <- asv1[rowSums(asv1) > 0, ]
hel <- decostand(as.data.frame(t(asv2)), method = "hellinger")
m <- as.matrix(vegdist(hel, method = "bray"))
long <- melt(m)[melt(upper.tri(m))$value, ]
names(long) <- c("si1", "si2", "dist")
both <- function(df, pattern) apply(df[, c(1, 2)], 1, function(x) all(grepl(pattern, x)))
long$SITE <- "Not"
long$SITE[both(long, "P[ABC]")] <- "AZ"
long$SITE[both(long, "S[ABC]")] <- "SG"
long$SITE[both(long, "L[ABC]")] <- "LC"
long$SITE[both(long, "N[ABC]|NAC")] <- "NB"
long <- long[long$SITE != "Not", ]
long$Group <- "interGrp"
long$Group[both(long, "^e")] <- "eDNA"
long$Group[apply(long[, c(1, 2)], 1, function(x) all(!grepl("^e", x)))] <- "iDNA"
long$SITE <- factor(long$SITE, levels = c("AZ", "SG", "LC", "NB"), labels = c("AZ", "SG", "LC", "NA"))
long$Group <- factor(long$Group, levels = c("iDNA", "eDNA", "interGrp"))
stopifnot(max(long$dist) <= 1)
pool_lab <- c(iDNA = "intra-iDNA pool", eDNA = "intra-eDNA pool", interGrp = "inter pools")
axis_lab <- c(iDNA = "intra-iDNA\npool", eDNA = "intra-eDNA\npool", interGrp = "inter\npools")

figa3 <- ggplot(long, aes(Group, dist, fill = Group)) +
  geom_violin() +
  geom_boxplot(width = .1, fill = "white", outlier.size = 1.4) +
  scale_x_discrete(labels = axis_lab) +
  facet_wrap(~SITE, scales = "fixed") +
  scale_fill_manual(values = c("dodgerblue2", "darkorange", "gray"), labels = pool_lab, name = "DNA pools") +
  scale_y_continuous(breaks = seq(.25, 1, .25), expand = expansion(mult = c(.03, .03))) +
  # labels to the right of square keys: with labels below, ggplot2 3.5 stretches the keys to the label width
  guides(fill = guide_legend(keywidth = unit(.36, "in"), keyheight = unit(.36, "in"))) +
  labs(x = NULL, y = "Bray–Curtis distance") +
  theme_minimal(base_family = FONT) +
  theme(legend.position = "top", legend.justification = "left",
        legend.title = element_text(size = 15, face = "bold"),
        legend.key.spacing.x = unit(.22, "in"),
        legend.text = element_text(size = 13, margin = margin(l = 5)),
        strip.background = element_rect(fill = "grey", colour = "black", linewidth = 1),
        strip.text = element_text(colour = "white", face = "bold", size = 17, margin = margin(8, 0, 8, 0)),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.text.x = element_text(size = 13, colour = "black", lineheight = .9),
        axis.text.y = element_text(size = 13, colour = "grey20"),
        axis.title.y = element_text(size = 15, face = "bold"),
        panel.spacing = unit(.6, "lines"),
        plot.margin = margin(6, 8, 6, 6))
ggsave(file.path(out, "Figure_A3.png"), figa3, width = 8, height = 8.4, dpi = 300, bg = "white", device = ragg::agg_png)
print(table(long$SITE, long$Group))
print(aggregate(dist ~ SITE + Group, long, median))
