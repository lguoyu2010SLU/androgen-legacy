suppressPackageStartupMessages({ library(Seurat); library(SingleCellExperiment); library(scDblFinder); library(BiocParallel); library(dplyr) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/02_filter"; dir.create(out, recursive=TRUE, showWarnings=FALSE)
set.seed(1234)
obj <- readRDS("results/01_qc/obj_raw_merged.rds")
n0 <- table(obj$sample)

keep <- obj$nFeature_RNA >= 300 & obj$nFeature_RNA <= 6500 & obj$nCount_RNA <= 40000 & obj$percent.mt < 5
obj <- subset(obj, cells = colnames(obj)[keep])
n1 <- table(obj$sample)

sce <- SingleCellExperiment(list(counts = LayerData(obj, assay="RNA", layer="counts")))
sce$sample <- as.character(obj$sample)
sce <- scDblFinder(sce, samples="sample", dbr=0.04, dbr.sd=0.02, BPPARAM=MulticoreParam(4, RNGseed=1234))
obj$scDblFinder.class <- sce$scDblFinder.class
obj$scDblFinder.score <- sce$scDblFinder.score
dbl <- table(obj$sample, obj$scDblFinder.class)[, "doublet"]
obj <- subset(obj, subset = scDblFinder.class == "singlet")
n2 <- table(obj$sample)

s <- names(n0)
summ <- data.frame(sample=s, raw=as.vector(n0[s]), after_QC=as.vector(n1[s]), doublets=as.vector(dbl[s]), final=as.vector(n2[s]))
summ$doublet_pct <- round(100*summ$doublets/summ$after_QC, 1)
summ$pct_kept <- round(100*summ$final/summ$raw, 1)
write.csv(summ, file.path(out, "filter_summary.csv"), row.names=FALSE)
options(width=200); print(summ)
cat("Cells by subject x condition:\n"); print(table(obj$subject, obj$condition))

saveRDS(obj, file.path(out, "obj_filtered.rds"))
cat("Done. Final cells:", ncol(obj), "\n")
