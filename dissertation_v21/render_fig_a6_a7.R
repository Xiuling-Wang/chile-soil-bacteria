#!/usr/bin/env Rscript
# Thesis V13 Figures A6 and A7 (published Figs. S6 and S7: top 50 bacterial ASVs at 40-120 and 120-200 cm), Claude 2026-11-27.
#
# The printed S6/S7 exist only as 220-dpi images (from the published supplementary file); their base plots came from
# 26_figS06_S07_top_asvs.R and were finished in Illustrator (grey iDNA bands, site and DNA-pool
# headers, dashed site dividers, short taxon labels). The archive's script/30 rebuild uses a different layout.
# This script recomputes the data exactly as script 26 (same files, same top-50 rule, same taxonomic ordering, same palette)
# and draws them in the printed layout. Readability changes only, as agreed for Figure 10:
#   - title "Top 50 ASVs (40–120 cm)", axis title "Depth (cm)", legend "Relative Abundance (%)", as in Figure 10;
#   - en dashes in the depth labels; printed at 600 dpi for the text width;
#   - the largest bubble limited to the column width, so that the AD3 ASV_2 bubbles no longer overlap.
# A third run for 0-40 cm is drawn only to check the method against the published Figure 5 (thesis Figure 10).
# Data are read from the closed 01 archive and nothing is written there.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(tibble) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2])) {
  stop("Expected <study-input-root> <new-output-dir>.", call. = FALSE)
}
ARCH <- normalizePath(args[1], mustWork = TRUE)
OUT <- args[2]
dir.create(OUT, recursive = TRUE)
asv <- read.table(file.path(ARCH, "data/processed/bac_200_9435rarefild/asv_rare_200.txt"), row.names = 1, header = TRUE)
env <- read.csv(file.path(ARCH, "data/raw/env_2024.csv"), row.names = 1, header = TRUE)
tax <- read.table(file.path(ARCH, "data/processed/bac_200_9435rarefild/tax_rare_200.txt"), row.names = 1, header = TRUE)

PAL <- c("p__Firmicutes" = "#a6cee3", "p__Chloroflexi" = "#27cdb2", "p__Proteobacteria" = "#afa523",
         "p__Actinobacteriota" = "#b2df8a", "p__Verrucomicrobiota" = "#238f1c", "p__GAL15" = "#1f78b4",
         "p__Acidobacteriota" = "#f1393b", "p__Nitrospirota" = "#fb9a99", "p__Methylomirabilota" = "#ffcd8d",
         "p__Myxococcota" = "#ff7f00", "p__Gemmatimonadota" = "#e4c4f2", "Environment" = "#2c59ed",
         "p__NA" = "#dfd3c7", "p__RCP2-54" = "#e37bf2", "p__Planctomycetota" = "#b15928")  # script 26

short_label <- function(P, C, O, Fa, G, id) {  # lowest informative rank, as printed: "(g)Genus ASV_12"
  clean <- function(v) sub("^Candidatus_", "Candidatus ", sub("^[kpcofg]__", "", v))
  bad <- function(v) is.na(v) | v == "" | grepl("^[kpcofg]__(NA)?$", v) |
    grepl("uncultured|unclassified|metagenome", v, ignore.case = TRUE)
  ifelse(!bad(G), paste0("(g)", clean(G), " ", id),
  ifelse(!bad(Fa), paste0("(f)", clean(Fa), " ", id),
  ifelse(!bad(O), paste0("(o)", clean(O), " ", id),
  ifelse(!bad(C), paste0("(c)", clean(C), " ", id), paste0("(p)", clean(P), " ", id)))))
}

top50 <- function(keep) {  # script 26: group means of rarefied counts, column-normalised, top 50 by mean
  e1 <- env[rownames(env) %in% colnames(asv) & keep(env$depth), ]
  a1 <- asv[, colnames(asv) %in% rownames(e1)]
  a2 <- a1[rowSums(a1) > 0, ]
  grp <- e1[colnames(a2), "site_dna_depth"]
  m <- sapply(unique(e1$site_dna_depth), function(g) rowMeans(a2[, grp == g, drop = FALSE]))
  ra <- sweep(m, 2, colSums(m), "/") * 100
  top <- ra[order(-rowMeans(ra)), ][1:50, ]
  tt <- tax[rownames(top), ]
  ord <- order(tt$Phylum, tt$Class, tt$Order, tt$Family, tt$Genus, rownames(tt), method = "radix")
  top <- top[ord, ]; tt <- tt[ord, ]
  lab <- short_label(tt$Phylum, tt$Class, tt$Order, tt$Family, tt$Genus, rownames(tt))
  as.data.frame(top) %>% rownames_to_column("asv") %>% mutate(row = seq_len(n()), label = lab, phylum = tt$Phylum) %>%
    pivot_longer(-c(asv, row, label, phylum), names_to = "group", values_to = "ra")
}

draw <- function(d, depths, title, file, max_size, breaks, H_CM = 13.5) {
  sites <- c("AZ", "SG", "LC", "NB"); pools <- c("iDNA", "eDNA")
  cols <- unlist(lapply(sites, function(s) unlist(lapply(pools, function(p) paste0(s, p, depths)))))
  stopifnot(all(d$group %in% cols), length(cols) == 32)
  d <- d %>% mutate(x = match(group, cols)) %>% filter(ra > 0)
  rows <- d %>% distinct(row, label)
  n <- max(d$row)
  lab_x <- gsub("_", "–", sub("cm$", "", depths))
  ink <- "#4D4D4D"
  bands <- data.frame(x0 = c(0.5, 8.5, 16.5, 24.5), x1 = c(4.5, 12.5, 20.5, 28.5))
  heads <- data.frame(x = c(4.5, 12.5, 20.5, 28.5), lab = c("AZ", "SG", "LC", "NA"))
  subs <- data.frame(x = c(2.5, 6.5, 10.5, 14.5, 18.5, 22.5, 26.5, 30.5), lab = rep(pools, 4))
  p <- ggplot(d) +
    geom_rect(data = bands, aes(xmin = x0, xmax = x1, ymin = 0.5, ymax = n + 0.5), fill = "#D9D9D9", inherit.aes = FALSE) +
    geom_hline(yintercept = 1:n, colour = "grey78", linewidth = 0.12) +
    geom_vline(xintercept = 1:32, colour = "grey78", linewidth = 0.12) +
    geom_vline(xintercept = c(8.5, 16.5, 24.5), linetype = "longdash", linewidth = 0.45, colour = "black") +
    geom_point(aes(x = x, y = row, size = ra, colour = phylum), alpha = 0.9, stroke = 0) +
    annotate("text", x = heads$x, y = n + 2.75, label = heads$lab, fontface = "bold", size = 8 / .pt, colour = ink) +
    annotate("text", x = subs$x, y = n + 1.3, label = subs$lab, size = 6.6 / .pt, colour = ink) +
    scale_x_continuous(breaks = 1:32, labels = rep(lab_x, 8), limits = c(0.5, 32.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = rows$row, labels = rows$label, limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    scale_colour_manual(values = PAL, labels = function(v) sub("^p__", "", v), name = "Phylum") +
    scale_size_area(max_size = max_size, breaks = breaks, labels = format(breaks, nsmall = 1),
                    name = "Relative Abundance (%)") +
    coord_cartesian(clip = "off") +
    labs(x = "Depth (cm)", y = NULL, title = title) +
    guides(colour = guide_legend(override.aes = list(size = 2.6), order = 2), size = guide_legend(order = 1)) +
    theme_minimal(base_family = "Arial", base_size = 6.5) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      axis.ticks.length = unit(0.9, "mm"),
      axis.text.y = element_text(size = 5.8, colour = "#333333", margin = margin(r = 1)),
      axis.text.x = element_text(size = 5.6, colour = "#333333", angle = 45, hjust = 1, vjust = 1),
      axis.title.x = element_text(size = 6.8, colour = "black", margin = margin(t = 2)),
      plot.title = element_text(size = 8.2, colour = "black", margin = margin(b = 14)),
      plot.title.position = "plot",
      legend.title = element_text(size = 6.4, colour = "black"),
      legend.text = element_text(size = 6, colour = "black"),
      legend.key.size = unit(3.2, "mm"),
      legend.spacing.y = unit(1, "mm"),
      plot.margin = margin(4, 4, 2, 2)
    )
  ggsave(file.path(OUT, paste0(file, ".pdf")), p, width = 15.92, height = H_CM, units = "cm", device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT, paste0(file, ".png")), p, width = 15.92, height = H_CM, units = "cm", dpi = 600, bg = "white")
  write.csv(d %>% select(asv, label, phylum, group, ra), file.path(OUT, paste0(file, "_data.csv")), row.names = FALSE)
  cat(file, ": rows", n, " max RA", round(max(d$ra), 2), "\n")
}

A6 <- top50(function(z) z > 40 & z < 120)
A7 <- top50(function(z) z > 120 & z < 200)
C40 <- top50(function(z) z < 40)
# bubble size: area proportional to relative abundance (as published); the largest bubble at most one column wide
draw(A6, c("40_60cm", "60_80cm", "80_100cm", "100_120cm"), "Top 50 ASVs (40–120 cm)", "Figure_A6", 4.6, c(0.1, 1, 4, 8, 16))
draw(A7, c("120_140cm", "140_160cm", "160_180cm", "180_200cm"), "Top 50 ASVs (120–200 cm)", "Figure_A7", 4.6, c(0.1, 1, 4, 8, 15))
draw(C40, c("0_5cm", "5_10cm", "10_20cm", "20_40cm"), "Top 50 ASVs (0–40 cm)", "check_0-40", 4.6, c(0.1, 1, 2, 4, 6))
