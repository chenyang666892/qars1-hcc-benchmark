suppressMessages({library(fgsea); library(BiocParallel)})
V6 <- file.path(Sys.getenv("PROJECT_ROOT", "."), "审稿_20261027/analysis/v6")
OUT <- file.path(Sys.getenv("PROJECT_ROOT", "."), "大修_20261217/P2/outputs")
r <- read.csv(file.path(V6, "branches/S2/gsea_ranked_list.csv"), row.names=1, check.names=FALSE)
stats <- r[[1]]; names(stats) <- rownames(r)
sets <- c("HALLMARK_MYC_TARGETS_V1","HALLMARK_MYC_TARGETS_V2","HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT")
pathways <- lapply(sets, function(s){ l <- strsplit(readLines(file.path(V6,"config/genesets",paste0(s,".gmt"))), "\t")[[1]]; l[-(1:2)] })
names(pathways) <- sets
set.seed(20261217)
res <- fgseaSimple(pathways=pathways, stats=stats, nperm=1000, minSize=15, maxSize=500, BPPARAM=SerialParam())
res <- as.data.frame(res[,c("pathway","pval","ES","NES","size")])
res$parameters <- "fgseaSimple nperm=1000 minSize=15 maxSize=500 seed=20261217; 13,025-gene ranked list"
write.csv(res, file.path(OUT,"p2_09_gsea_rerun.csv"), row.names=FALSE)
cat("saved\n"); print(res)
