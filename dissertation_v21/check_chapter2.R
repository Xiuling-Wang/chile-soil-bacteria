# Reproduce the Chapter 2 profile-level tests using the archived bacterial analysis inputs.
suppressPackageStartupMessages(library(vegan))
options(digits = 12)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2])) {
  stop("Usage: Rscript dissertation_v21/check_chapter2.R <study-input-root> <new-output-dir>", call. = FALSE)
}
archive <- normalizePath(args[1], mustWork = TRUE)
review <- args[2]
dir.create(review, recursive = TRUE)
processed <- file.path(archive, "data", "processed", "bac_200_9435rarefild")
counts_path <- file.path(processed, "asv_rare_200.txt")
alpha_path <- file.path(processed, "alpha_diversity.txt")
env_path <- file.path(archive, "data", "raw", "env_2024.csv")
taxa <- t(as.matrix(read.delim(counts_path, row.names = 1, check.names = FALSE)))
env <- read.csv(env_path, stringsAsFactors = FALSE)
alpha <- read.delim(alpha_path)
stopifnot(!anyDuplicated(env$sample_id), !anyDuplicated(alpha$sample_id))
env <- env[match(rownames(taxa), env$sample_id), ]
alpha <- alpha[match(rownames(taxa), alpha$sample_id), ]
complete_original <- complete.cases(env)
stopifnot(identical(env$sample_id, rownames(taxa)), identical(alpha$sample_id, env$sample_id),
          nrow(taxa) == 257L, sum(complete_original) == 219L,
          all(rowSums(taxa) == 9435), !anyDuplicated(env[c("site_pit", "depth", "dna_type")]))
stopifnot(max(abs(vegan::diversity(taxa) - alpha$Shannon)) < 5.1e-10,
          max(abs(vegan::diversity(taxa, index = "simpson") - alpha$Simpson)) < 5.1e-10)
env$library_id <- sub(".*_", "", env$sample_id)
stopifnot(all(env$library_id %in% c("lib1", "lib2", "lib3")))
write_tsv <- function(x, name) {
  write.table(x, file.path(review, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
matched <- function(keep) {
  m <- env[keep, ]
  by <- c("site", "site_pit", "depth", "layer_label")
  cols <- c(by, "sample_id", "library_id")
  i <- m[m$dna_type == "iDNA", cols]
  e <- m[m$dna_type == "eDNA", cols]
  z <- merge(i, e, by = by, suffixes = c("_i", "_e"))
  stopifnot(!anyDuplicated(z[c("site_pit", "depth")]),
            all(z$sample_id_i %in% rownames(taxa)), all(z$sample_id_e %in% rownames(taxa)))
  z
}
mean_by_profile <- function(x, group) {
  n <- table(group)
  m <- rowsum(x, group, reorder = TRUE)
  sweep(m, 1, as.numeric(n[rownames(m)]), "/")
}
row_result <- function(test, a, row, n_profiles, n_positions, n_permutations) {
  data.frame(test, n_profiles, n_positions, n_permutations,
             pseudo_F = a$F[row], R2_of_total_at_this_scale = a$R2[row], p = a[["Pr(>F)"]][row])
}
site_test <- function(position_means, z, title) {
  x <- mean_by_profile(position_means, z$site_pit)
  site <- factor(z$site[match(rownames(x), z$site_pit)])
  stopifnot(length(levels(site)) == 4L, all(table(site) >= 2L),
            all(table(site) <= 3L), nrow(x) == length(unique(z$site_pit)))
  d <- vegdist(x, method = "bray")
  set.seed(20261126)
  a <- adonis2(d ~ site, permutations = 9999)
  row_result(title, a, 1, nrow(x), nrow(z), 9999L)
}
paired_test <- function(first, second, title, n_positions) {
  profiles <- intersect(rownames(first), rownames(second))
  first <- first[profiles, , drop = FALSE]
  second <- second[profiles, , drop = FALSE]
  k <- length(profiles)
  profile <- factor(rep(profiles, 2))
  contrast <- factor(rep(c("first", "second"), each = k))
  d <- vegdist(rbind(first, second), method = "bray")
  # Enumerate each within-profile exchange once, keeping identity for the
  # observed statistic only. Keep all depths in the profile together.
  swaps <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k)))
  swaps <- swaps[rowSums(swaps) > 0, , drop = FALSE]
  permutations <- t(apply(swaps, 1, function(s) {
    j <- seq_len(k)
    c(ifelse(s, j + k, j), ifelse(s, j, j + k))
  }))
  stopifnot(nrow(permutations) == 2^k - 1L, all(apply(permutations, 1, function(ix) all(profile[ix] == profile))))
  a <- adonis2(d ~ profile + contrast, by = "terms", permutations = permutations)
  row_result(title, a, match("contrast", rownames(a)), k, n_positions, nrow(permutations))
}
sets <- list(rarefied_257 = rep(TRUE, nrow(env)), published_complete_219 = complete_original)
tests <- list()
directions <- list()
members <- list()
for (dataset in names(sets)) {
  z <- matched(sets[[dataset]])
  # Every library was rarefied to the same total, so averaging counts gives
  # exactly the same Bray-Curtis distances as averaging relative abundances.
  i <- taxa[z$sample_id_i, , drop = FALSE]
  e <- taxa[z$sample_id_e, , drop = FALSE]
  center <- (i + e) / 2
  result <- list(site_test(center, z, "site_across_profile_means"),
                 paired_test(mean_by_profile(i, z$site_pit), mean_by_profile(e, z$site_pit),
                             "iDNA_vs_eDNA_paired_profiles", nrow(z)))
  # Original study specified these depth bands. Test the end bands only,
  # as a contrast distinct from the original sample-level linear depth term.
  top <- z$layer_label == "0_40cm"
  deep <- z$layer_label == "120_200cm"
  usable <- intersect(unique(z$site_pit[top]), unique(z$site_pit[deep]))
  top <- top & z$site_pit %in% usable
  deep <- deep & z$site_pit %in% usable
  result[[3]] <- paired_test(mean_by_profile(center[top, , drop = FALSE], z$site_pit[top]),
                             mean_by_profile(center[deep, , drop = FALSE], z$site_pit[deep]),
                             "0_40_vs_120_200_cm_paired_profiles", sum(top | deep))
  # Independent depth-coverage check: use only depths at which every
  # retained profile had two recovered pools. Choose on coverage, not effect size.
  eligible_depths <- Reduce(intersect, split(z$depth, z$site_pit))
  if (length(eligible_depths)) {
    take <- z$depth %in% eligible_depths
    label <- paste("site_at_common_midpoint_cm", paste(sort(eligible_depths), collapse = "_"), sep = "_")
    result[[4]] <- site_test(center[take, , drop = FALSE], z[take, ], label)
  }
  tab <- do.call(rbind, result)
  tab$dataset <- dataset
  tests[[dataset]] <- tab
  for (metric in c("Shannon", "Simpson")) {
    v <- setNames(alpha[[metric]], alpha$sample_id)
    delta <- v[z$sample_id_e] - v[z$sample_id_i]
    d <- aggregate(unname(delta), z[c("site", "site_pit")], mean)
    names(d)[3] <- "mean_eDNA_minus_iDNA"
    d$paired_depths <- as.integer(table(z$site_pit)[d$site_pit])
    d$metric <- metric
    d$dataset <- dataset
    directions[[paste(dataset, metric)]] <- d
  }
  z$dataset <- dataset
  members[[dataset]] <- z
}
write_tsv(do.call(rbind, tests), "profile_tests.tsv")
write_tsv(do.call(rbind, directions), "alpha_by_profile.tsv")
write_tsv(do.call(rbind, members), "matched_samples.tsv")
print(do.call(rbind, tests))
cat("Input MD5\n")
print(tools::md5sum(c(counts_path, alpha_path, env_path)))
cat("R", as.character(getRversion()), "vegan", as.character(packageVersion("vegan")),
    "permute", as.character(packageVersion("permute")), "\n")
