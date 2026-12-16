args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Supply the supplement directory and an output directory")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "soil.R"), encoding="UTF-8")
source(file.path(here, "models.R"), encoding="UTF-8")
e <- load_working(file.path(here,"inputs","soil.tsv"),"bacteria")
out <- args[2]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
pools <- c("iDNA","eDNA")

book <- file.path(args[1],"Tables_A1-A6_Bacteria.xlsx")
panel <- function(sheet,range=NULL) as.data.frame(read_excel(book,sheet=sheet,range=range))
compact <- function(f, row_names=1L) {
  read.delim(file.path(here,"inputs",paste0(f,".tsv")),row.names=row_names,
             na.strings="",check.names=FALSE)
}
fits <- lapply(pools, function(pool) {
  x <- as.matrix(compact(paste0(pool,"_bray")))
  stopifnot(identical(rownames(x), colnames(x)), isSymmetric(x), all(diag(x)==0))
  env_model(as.dist(x),e,pool,"bacteria")
})
fit <- do.call(rbind,lapply(fits,"[[","fit"))
tr <- do.call(rbind,lapply(fits,"[[","detail"))
ref <- panel("Soil_models","A3:M25")
idx <- match(ref[[1]],fit$pool)
stopifnot(identical(ref[[1]],tr$pool),identical(ref[[3]],tr$predictor))
agree(tr[c(2,4:8)],ref[c(2,4:8)],"Soil_models terms")
agree(fit[idx, c(3,5:8)],ref[9:13],"Soil_models overall")
save_table(fit,"Fig7_fit.tsv")
save_table(tr,"Fig7_terms.tsv")
# One record per soil. Eleven profiles contribute to all twelve layers.
s <- subset(e,dna_type=="iDNA" & !is.na(C) & !is.na(N) & !is.na(Alo))
stopifnot(nrow(s)==132L, length(unique(s$site_pit))==11L)
props <- c("depth","pH","Conductivity","moisture","CN","C","N","Feo","Fed","Fep",
           "Alo","Alp","Sio","Mnd","Mno","Mnp","NH4","NO3")
stopifnot(all(complete.cases(s[,props])))
by_layer <- split(s,s$group)
summary_rows <- do.call(rbind,lapply(by_layer, function(g) {
  x <- g[props[-1]]
  data.frame(site=display_site(g$site[1]),depth=gsub("_","–",g$depths_cm[1]),
             property=unname(soil_names[names(x)]),profiles=nrow(x),
             mean=colMeans(x),sd=vapply(x,sd,numeric(1)))
}))
align_key <- function(tab,cols) do.call(paste,c(unname(as.list(tab[,cols])),sep="|"))
align_rows <- function(obs,ref,cols) {
  ox <- align_key(obs,cols)
  rx <- align_key(ref,cols)
  stopifnot(!anyDuplicated(ox),!anyDuplicated(rx),setequal(ox,rx))
  obs[match(rx,ox),]
}
ref <- panel("Soil_summary","A3:G819")
summary_rows <- align_rows(summary_rows,ref,1:3)
agree(summary_rows[4:6],ref[5:7],"Soil_summary")
save_table(summary_rows,"A1_soil.tsv")
# Use two-sided t approximations for correlations, with pair-specific n.
tests <- function(id, x, y, method, pool, holm=FALSE, triangle=FALSE) {
  stopifnot(identical(rownames(x),rownames(y)))
  r <- cor(x,y,method=method,use="pairwise.complete.obs")
  nn <- crossprod(!is.na(x),!is.na(y))
  tval <- abs(r)*sqrt((nn-2)/pmax(1-r^2,.Machine$double.eps))
  pv <- 2*pt(tval,nn-2,lower.tail=FALSE)
  keep <- if(triangle) upper.tri(r) else matrix(TRUE,nrow(r),ncol(r))
  ix <- which(keep,arr.ind=TRUE)
  data.frame(figure=id,method=method,pool=pool,first=rownames(r)[ix[,1]],
             second=colnames(r)[ix[,2]],n=nn[keep],r=r[keep],p=pv[keep],
             adjustment=if(holm) "Holm" else "Unadjusted",
             adjusted=if(holm) p.adjust(pv[keep],method="holm") else NA_real_)
}
prop_matrix <- function(g,keys) {
  x <- as.matrix(g[,keys])
  colnames(x) <- soil_names[keys]
  x
}
s2 <- prop_matrix(s,props)
a2 <- tests("A2",s2,s2,"spearman",NA_character_,TRUE,TRUE)
# Hold A3 membership fixed and use the same eigengenes in all three panels.
a3 <- panel("Table A3 Module membership")
u <- compact("module_counts")
sm <- compact("module_samples",NULL)
stopifnot(identical(a3[[1]],colnames(u)[-1]),nrow(a3)==696L,
          identical(e[sm$sample,"group"],sm$group),all(e[sm$sample,"dna_type"]=="iDNA"),
          all(as.vector(table(factor(sm$group,levels=rownames(u))))*9435==u$total))
v <- 100*as.matrix(u[,-1])/u$total
v[v<0.05] <- 0
v <- v/rowSums(v)
colors <- setdiff(unique(a3[[2]]),"grey")
eig <- vapply(colors,function(k) {
  y <- scale(sqrt(v[,a3[[2]]==k,drop=FALSE]))
  z <- svd(y,nu=1,nv=0)$u[,1]
  if(cor(z,rowMeans(y))<0) -z else z
}, numeric(nrow(v)))
rownames(eig) <- rownames(v)
colnames(eig) <- paste0("M",a3[[5]][match(colors,a3[[2]])]," (",colors,")")
stopifnot(nrow(eig)==48L,ncol(eig)==17L)
save_table(data.frame(group=rownames(eig),eig,check.names=FALSE),"A9_A11_eigengenes.tsv")
traits <- vapply(names(soil_names),function(nm) {
  tapply(e[sm$sample,nm],sm$group,mean,na.rm=TRUE)[rownames(v)]
},numeric(nrow(v)))
dimnames(traits) <- list(rownames(v),unname(soil_names))
indicator <- function(keys) {
  z <- 1L*outer(keys,unique(keys),"==")
  dimnames(z) <- list(rownames(v),unique(keys))
  z
}
sites <- indicator(display_site(sub("_.*","",rownames(v))))
depths <- indicator(gsub("_","–",substring(rownames(v),4)))
a9 <- tests("A9",eig,traits,"pearson","iDNA")
a10 <- tests("A10",eig,sites,"pearson","iDNA")
a11 <- tests("A11",eig,depths,"pearson","iDNA")
a12 <- lapply(pools,function(pool) {
  g <- as.matrix(compact(paste0(pool,"_genera")))/9435
  keys <- c("depth","pH","Conductivity","moisture","C","N","Feo","Alo","Sio","Mno","NH4","NO3")
  stopifnot(all(e[rownames(g),"dna_type"]==pool),ncol(g)==20L)
  tests("A12",g,prop_matrix(e[rownames(g),],keys),"spearman",pool,TRUE)
})
ct <- rbind(a2,a9,a10,a11,a12[[1]],a12[[2]])
ct$method <- ifelse(ct$method=="pearson","Pearson","Spearman")
ref <- panel("Correlations","A3:J1231")
ct <- align_rows(ct,ref,1:5)
stopifnot(identical(ct$adjustment,ref[[9]]))
for (f in unique(ct$figure)) {
  sel <- which(ct$figure==f)
  agree(ct[sel,c(6:8,10)],ref[sel,c(6:8,10)],f)
}
save_table(ct,"Correlations.tsv")
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
message("Matched two models, 22 terms, 816 summaries and 1,228 correlations.")
