# Optional reconstruction of the compact inputs from the 9,435-read tables.
# Usage: Rscript prepare_community.R asv_rare_200.txt tax_rare_200.txt env_2024.csv Tables_A1-A6_Bacteria.xlsx OUT
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"soil.R"))
e <- read_soil(args[3])
out <- args[5]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
read_matrix <- function(p) read.delim(p, row.names=1, check.names=FALSE)
a <- as.matrix(read_matrix(args[1]))
tax <- read_matrix(args[2])[rownames(a), ]
ids <- colnames(a)
stopifnot(all(ids %in% rownames(e)), !anyDuplicated(ids), all(colSums(a)==9435),
          identical(rownames(a),rownames(tax)))
write_compact <- function(x, fname) {
  write.table(x, file.path(out, fname), row.names=FALSE, sep="\t", quote=FALSE)
}
for (pool in c("iDNA","eDNA")) {
  u <- ids[e[ids,"dna_type"] == pool]
  abund <- a[,u,drop=FALSE]
  dis <- vegan::vegdist(vegan::decostand(t(abund), "hellinger"), "bray")
  write_compact(data.frame(sample=u, as.matrix(dis), check.names=FALSE), paste0(pool,"_bray.tsv"))
  totals <- rowsum(abund, tax$Genus)
  top <- names(sort(rowSums(totals),decreasing=TRUE))
  stopifnot(top[1] == "g__NA")
  top <- top[2:21]
  g <- t(totals[top, ,drop=FALSE])
  colnames(g) <- sub("^g__","",top)
  write_compact(data.frame(sample=u,g,check.names=FALSE),paste0(pool,"_genera.tsv"))
  if(pool=="iDNA") {
    a3 <- readxl::read_excel(args[4],sheet="Table A3 Module membership")
    x <- rowsum(t(abund), e[u, "group"])
    stopifnot(nrow(x)==48L, nrow(a3)==696L, all(a3[[1]] %in% colnames(x)))
    write_compact(data.frame(group=rownames(x),total=rowSums(x),x[,a3[[1]]],check.names=FALSE),
                  "module_counts.tsv")
    write_compact(data.frame(sample=u,group=e[u,"group"]), "module_samples.tsv")
  }
}
