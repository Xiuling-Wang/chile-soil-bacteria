#!/usr/bin/env Rscript
# Thesis V13 Figure A2 (Spearman correlations among soil properties; published Fig. S2), Claude 2026-11-27.
# The printed S2 is a 220-dpi image with 20 variables; the archived vector S2 has 21 (Fe_ox/Fe_d was dropped at proof
# stage). This script reproduces the printed figure from the archived data, read only:
#   - 01 archive script/21: eDNA rows, depth < 200, the 20 printed variables, complete cases (n = 132), corr.test
#     (Spearman, Holm), corrplot lower triangle, squares, order = "hclust", rev(COL2("RdBu", 200)), stars where p < 0.05;
#   - total and inorganic P as in the published figures: the original sample values recovered in V42 for Figure A1
#     (verification/A1_P_source_crosswalk.csv; the single negative Pi is zero, as in the analysis table).
#   With these inputs the clustering order equals the printed one exactly (checked below).
# Readability changes: printed at 600 dpi; variable names with subscripts as printed, "Depth", "Moisture" capitalised like the
# other names, "C:N" as in the text; "Correlation (r)" with italic r.
# Output: Figure_A2_uncropped.pdf. Final crop and typographic adjustments were applied separately.
suppressPackageStartupMessages({ library(psych); library(corrplot) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || file.exists(args[3])) {
  stop("Usage: Rscript dissertation_v21/render_fig_a2.R <env_2024.csv> <A1_P_source_crosswalk.csv> <new-output-dir>", call. = FALSE)
}
env <- read.csv(args[1], header = TRUE)
cw <- read.csv(args[2])
out <- args[3]
dir.create(out, recursive = TRUE)
vars <- c("depth","pH","Conductivity","moisture","CN","C","N","Feo","Fed","Fep","Alo","Alp","Sio","Mnd","Mno","Mnp","NH4","NO3","Pt","Pi")
x <- na.omit(env[env$depth < 200 & env$dna_typen == 1, c("sample_id", vars)])
m <- match(x$sample_id, cw$sample_id); stopifnot(nrow(x) == 132, !anyNA(m))
x$Pt <- cw$Pt_source[m]
x$Pi <- pmax(cw$Pi_source[m], 0)
ct <- corr.test(x[, vars], x[, vars], use = "pairwise", method = "spearman", adjust = "holm", alpha = 0.05)
printed <- c("pH","Fed","Feo","Fep","NO3","Conductivity","NH4","depth","CN","Pi","C","N","moisture","Alo","Alp","Pt","Sio","Mnd","Mno","Mnp")
stopifnot(identical(vars[corrMatOrder(ct$r, order = "hclust")], printed))
lab <- c(depth = "Depth", pH = "pH", Conductivity = "Conductivity", moisture = "Moisture", CN = "C:N", C = "C", N = "N",
         Feo = "$Fe[ox]", Fed = "$Fe[d]", Fep = "$Fe[p]", Alo = "$Al[ox]", Alp = "$Al[p]", Sio = "$Si[ox]",
         Mnd = "$Mn[d]", Mno = "$Mn[ox]", Mnp = "$Mn[p]", NH4 = "$NH[4]*'-N'", NO3 = "$NO[3]*'-N'", Pt = "$P[t]", Pi = "$P[i]")
r <- ct$r; p <- ct$p
diag(p) <- 1  # no star on the diagonal, as in script 21 (P.diag) and the printed figure
dimnames(r) <- dimnames(p) <- list(lab[vars], lab[vars])
draw <- function() {
  par(family = "Arial", mar = c(0, 0, 0, 0))
  corrplot(corr = r, method = "square", type = "lower", order = "hclust", col = rev(COL2("RdBu", 200)),
           tl.col = "black", tl.cex = 1.05, p.mat = p, sig.level = 0.05, insig = "label_sig", pch.cex = 0.9,
           pch.col = "white", cl.pos = "b", cl.cex = 1.0, cl.ratio = 0.12, mar = c(0.5, 4.2, 0.5, 0.5))
  usr <- par("usr")
  text(0.3, usr[3] + 0.25 * (usr[4] - usr[3]) * 0.12 + 0.95, bquote(bold("Correlation (") * bolditalic(r) * bold(")")),
       adj = c(1, 0.5), cex = 1.05, xpd = NA)  # right-aligned just left of the colour bar
}
# The square plotting canvas is suitable for a subsequent display crop.
cairo_pdf(file.path(out, "Figure_A2_uncropped.pdf"), width = 15.92 / 2.54, height = 15.92 / 2.54, family = "Arial"); draw(); invisible(dev.off())
cat("Figure A2: n =", nrow(x), "; order as printed; stars:", sum(p[lower.tri(p)] < .05), "of", sum(lower.tri(p)), "pairs\n")
