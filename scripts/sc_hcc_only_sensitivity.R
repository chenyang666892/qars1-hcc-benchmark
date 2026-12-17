#!/usr/bin/env Rscript
# P2: GSE125449 Set 1 HCC-only sensitivity (4 HCC samples with malignant cells, 359 cells)
suppressMessages({library(rhdf5); library(Matrix)})
base <- Sys.getenv("PROJECT_ROOT", ".")
setwd(file.path(base, "大修_20261217/P2"))
f <- file.path(base, "output/tables/module2/GSE125449_QARS1_processed.h5ad")
ip <- as.integer(unlist(h5read(f,"X/indptr"))); ix <- as.integer(unlist(h5read(f,"X/indices")))
xv <- as.numeric(unlist(h5read(f,"X/data")))
vc <- as.character(unlist(h5read(f,"var/orig_symbol/categories")))
vk <- as.integer(unlist(h5read(f,"var/orig_symbol/codes"))); genes <- vc[vk+1]
X <- new("dgCMatrix", i=ix, p=ip, x=xv, Dim=c(length(genes), length(ip)-1L)); rownames(X) <- genes
scat <- as.character(unlist(h5read(f,"obs/sample_id/categories")))
sid <- scat[as.integer(unlist(h5read(f,"obs/sample_id/codes")))+1]
ctc <- as.character(unlist(h5read(f,"obs/cell_type/categories")))
ct <- ctc[as.integer(unlist(h5read(f,"obs/cell_type/codes")))+1]
bc <- as.character(unlist(h5read(f,"obs/_index")))
HCC <- c("S10_P05_LCP23","S12_P07_LCP30","S15_P09_LCP38","S21_P13_LCP37")
mal <- ct == "Malignant cell"
hcc <- mal & (sid %in% HCC)
cat("malignant:", sum(mal), " HCC malignant:", sum(hcc), "\n")
Xm <- X[, hcc, drop=FALSE]; sm <- sid[hcc]
q <- as.numeric(Xm["QARS",])
cat("HCC QARS1 detected:", sum(q>0), "/", length(q), " (", round(100*mean(q>0),1), "%)\n")

# scores from module5
scores <- read.csv(file.path(base, "output/tables/module5/functional_scores_per_cell.csv"))
bcm <- bc[mal]
m <- match(scores$cell_barcode, bcm)
stopifnot(!any(is.na(m)))
hcc_pos <- which(hcc)  # positions in full cell vector
# map hcc cells in malignant order
mal_idx <- which(mal)
hcc_in_mal <- match(hcc_pos, mal_idx)
keep_sc <- m %in% hcc_in_mal
sc <- scores[keep_sc,]
# order sc by m to align with Xm columns (which are hcc in original cell order)
sc <- sc[order(m[keep_sc]),]
stopifnot(nrow(sc)==length(q))
programmes <- c("score_OXPHOS","score_Aminoacyl_tRNA","score_UPR","score_Glycolysis")
d_of <- function(v, s) {
  g <- v>0; if (sum(g)<5 || sum(!g)<5) return(NA_real_)
  a <- s[g]; b <- s[!g]
  (mean(a)-mean(b)) / sqrt(((length(a)-1)*var(a)+(length(b)-1)*var(b))/(length(a)+length(b)-2))
}
out <- data.frame()
for (p in programmes) {
  s <- sc[[p]]
  obs <- d_of(q, s)
  pl_d <- sapply(pl <- { set.seed(20261103); det_all <- rowMeans(Xm>0); det_q <- mean(q>0); cand <- setdiff(names(det_all)[abs(det_all-det_q)<=0.02], "QARS"); sample(cand, min(300,length(cand))) }, function(g) d_of(as.numeric(Xm[g,]), s))
  pl_d <- pl_d[is.finite(pl_d)]
  emp_p <- (sum(abs(pl_d)>=abs(obs))+1)/(length(pl_d)+1)
  out <- rbind(out, data.frame(programme=p, n_cells=length(q), obs_d=round(obs,3), control_median=round(median(pl_d),3), control_q95=round(quantile(abs(pl_d),0.95),3), empirical_p=round(emp_p,4), n_controls=length(pl_d), n_candidates=length(pl)))
}
write.csv(out, "results/sc_hcc_only_programme_placebo.csv", row.names=FALSE)
print(out)
# hepatocyte score (17 markers z-scored across HCC malignant cells), patient-level Spearman
det <- sapply(rownames(X), function(g) mean(X[g, mal] > 0))
HEP <- c("ALB","APOA1","APOB","APOC3","TTR","TF","SERPINA1","FGA","FGB","FGG","CYP3A4","CYP2E1","CYP1A2","CPS1","TAT","HNF1A","HNF4A","ASGR1","HP","F9","F2","ITIH4")
HEP <- intersect(HEP, rownames(X)); keep <- names(which(sapply(HEP, function(g) mean(X[g,mal]>0) > 0.25)))
# restrict to markers kept on full malignant set (same 17 as main)
Z <- t(scale(t(as.matrix(Xm[keep,,drop=FALSE])))); Z[is.na(Z)] <- 0; hep <- colMeans(Z)
res <- data.frame()
for (s in sort(unique(sm))) {
  i <- which(sm==s); if (length(i)<15) next
  rho <- suppressWarnings(cor(q[i], hep[i], method="spearman"))
  res <- rbind(res, data.frame(sample=s, n_cells=length(i), n_qars_pos=sum(q[i]>0), rho=rho))
}
write.csv(res, "results/sc_hcc_only_per_sample_hepatocyte.csv", row.names=FALSE); print(res)
# depth-stratified (within patient tertiles of total UMI counts)
nct <- Matrix::colSums(X)[hcc]
res2 <- data.frame()
for (s in sort(unique(sm))) {
  i <- which(sm==s); if (length(i)<15) next
  br <- quantile(nct[i], c(0,1/3,2/3,1)); br[1] <- br[1]-1
  for (k in 1:3) {
    j <- i[nct[i] > br[k] & nct[i] <= br[k+1]]
    if (length(j)<10) next
    res2 <- rbind(res2, data.frame(sample=s, stratum=k, n=length(j), depth_med=median(nct[j]), rho=suppressWarnings(cor(q[j],hep[j],method="spearman"))))
  }
}
write.csv(res2, "results/sc_hcc_only_depth_strata.csv", row.names=FALSE); print(res2)
cat("evaluable strata:", sum(is.finite(res2$rho)), "/", nrow(res2), "\n")
cat("median within-stratum rho:", round(median(res2$rho[is.finite(res2$rho)]),3), "\n")
