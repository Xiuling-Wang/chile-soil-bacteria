# Reproduce the Chapter 2 profile-level tests using the archived bacterial analysis inputs.
suppressPackageStartupMessages(library(vegan))
options(digits = 12)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2])) {
  stop("Usage: Rscript soil_analysis/bacterial_pool_contrasts.R <study-input-root> <new-output-dir>", call. = FALSE)
}
archive <- normalizePath(args[1], mustWork = TRUE)
review <- args[2]
dir.create(review, recursive = TRUE)
processed <- file.path(archive, "data", "processed", "bac_200_9435rarefild")
counts_path <- file.path(processed, "asv_rare_200.txt")
alpha_path <- file.path(processed, "alpha_diversity.txt")
env_path <- file.path(archive, "data", "raw", "env_2024.csv")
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
taxa <- t(as.matrix(read.delim(counts_path, row.names=1,check.names=FALSE)))
en <- read.csv(env_path,check.names=FALSE)
target <- review
env=en[match(rownames(taxa),en$sample_id),];env$library_id=sub(".*_","",env$sample_id)
stopifnot(identical(rownames(taxa),env$sample_id),all(rowSums(taxa)==9435),nrow(taxa)==257)
z=matched(rep(TRUE,nrow(taxa)))
i=taxa[z$sample_id_i,,drop=FALSE];e=taxa[z$sample_id_e,,drop=FALSE]
stopifnot(nrow(z)==116)
by_pool=function(mat,pool){
 hi=z$layer_label=='0_40cm';lo=z$layer_label=='120_200cm';k=z$depth==150
 stopifnot(sum(hi|lo)==76,sum(k)==12,length(unique(z$site_pit[k]))==12)
 rbind(site_test(mat,z,paste("Site",pool)),site_test(mat[k,,drop=FALSE],z[k,],paste("140-160",pool)),
 paired_test(mean_by_profile(mat[hi,,drop=FALSE],z$site_pit[hi]),mean_by_profile(mat[lo,,drop=FALSE],z$site_pit[lo]),paste("Depth",pool),sum(hi|lo)))
}
a7=rbind(by_pool(i,"iDNA"),by_pool(e,"eDNA"),paired_test(mean_by_profile(i,z$site_pit),mean_by_profile(e,z$site_pit),'iDNA vs eDNA',nrow(z)))
stopifnot(all(a7$n_profiles==12),abs(a7[7,6]-.0375685)<1e-7)
print(a7,digits=8);write.csv(a7,file.path(target,'A7.csv'),row.names=FALSE)
bdir <- processed
bb <- taxa
tt=read.delim(file.path(bdir,'tax_rare_200.txt'),row.names=1,check.names=FALSE)
m=en[match(rownames(bb),en$sample_id),];stopifnot(identical(m$sample_id,rownames(bb)),all(colnames(bb)%in%rownames(tt)))
a=read.delim(file.path(bdir,"alpha_diversity.txt"),row.names=1,check.names=FALSE)[rownames(bb),]
stopifnot(max(abs(a$Shannon-diversity(bb)))<1e-6,max(abs(a$Simpson-diversity(bb,'simpson')))<1e-6)
phy=t(rowsum(t(bb),tt[colnames(bb),'Phylum']))/9435*100
ph=names(sort(colMeans(phy),decreasing=TRUE))[1:6]
print(ncol(phy));print(ph);print(colMeans(phy)[ph])
out=data.frame()
for(pool in c('iDNA','eDNA')){
 k=m$dna_type==pool
 vv=colMeans(phy[k,,drop=FALSE])
 print(pool);print(sum(k));print(vv[ph]);print(sum(vv>0))
 for(x in c("Shannon","Simpson")){
  y=cor.test(a[k,x],m$depth[k],method='spearman',exact=FALSE)
  print(c(x,rho=unname(y$estimate),p=y$p.value))
  out=rbind(out,data.frame(pool,n=sum(k),type=x,estimate=unname(y$estimate),p=y$p.value))
 }
 for(n in ph)out=rbind(out,data.frame(pool,n=sum(k),type=n,estimate=vv[n],p=NA_real_))
}
write.csv(out,file.path(target,'alpha_phyla.csv'),row.names=FALSE)
