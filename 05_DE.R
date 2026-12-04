suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(Matrix); library(dplyr); library(ggplot2) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/05_DE"; for (d in c("edgeR","seurat_FindMarkers","MDS")) dir.create(file.path(out,d), recursive=TRUE, showWarnings=FALSE)
set.seed(1234)
obj <- readRDS("results/04_annot/obj_annotated.rds")

fine <- c("0"="NK CD56dim","1"="CD4 memory T","2"="CD8 effector memory T","3"="Classical monocytes","4"="CD4 naive T","5"="Basophils","6"="B cells","7"="MAIT","8"="Treg","9"="NK CD56bright","10"="T unresolved","11"="CD4 memory T (S01 mito-high)","12"="NK activated","13"="CD4 naive T (S02 mito-high)","14"="Monocytes IEG-high","15"="NK ISG-high","16"="Neutrophils LDG","17"="Platelet/Mk","18"="pDC","19"="Plasmablasts")
broad <- c("0"="NK","12"="NK","15"="NK","1"="CD4_memory_T","11"="CD4_memory_T","4"="CD4_naive_T","13"="CD4_naive_T","2"="CD8_TEM","3"="Classical_Mono","5"="Basophils","6"="B_cells","7"="MAIT","8"="Treg","9"="NK_CD56bright","10"="T_unresolved","14"="Mono_IEG","16"="Neutrophils","17"="Platelet_Mk","18"="pDC","19"="Plasmablasts")
cl <- as.character(obj$h_clusters)
obj$celltype_fine <- unname(fine[cl]); obj$celltype <- unname(broad[cl])
write.csv(obj@meta.data, file.path(out, "cell_metadata.csv"))
ggsave(file.path(out, "umap_celltypes.png"), DimPlot(obj, reduction="umap_h", group.by="celltype_fine", label=TRUE, repel=TRUE, raster=FALSE, pt.size=0.1, label.size=3) + NoLegend(), width=11, height=9, dpi=150)

## ---- composition: % of sample, and paired log2(C/A) per subject ----
smeta <- unique(obj@meta.data[, c("sample","subject","condition")]); rownames(smeta) <- smeta$sample
P <- 100 * prop.table(table(obj$sample, obj$celltype_fine), 1)
P <- P[rownames(P) %in% rownames(smeta), , drop=FALSE]
write.csv(as.data.frame.matrix(round(P,3)), file.path(out, "composition_percent_by_sample.csv"))
subs <- sort(unique(smeta$subject))
L <- sapply(subs, function(s) { a <- smeta$sample[smeta$subject==s & smeta$condition=="A"]; c <- smeta$sample[smeta$subject==s & smeta$condition=="C"]; log2((P[c,]+0.05)/(P[a,]+0.05)) })
comp <- data.frame(celltype=colnames(P), meanPct_A=round(colMeans(P[smeta$sample[smeta$condition=="A"],,drop=FALSE]),2), meanPct_C=round(colMeans(P[smeta$sample[smeta$condition=="C"],,drop=FALSE]),2), round(L,2), mean_log2FC=round(rowMeans(L),2), same_direction_all3=apply(L,1,function(x) all(x>0)|all(x<0)))
comp$paired_t_p <- apply(L, 1, function(x) tryCatch(signif(t.test(x)$p.value,3), error=function(e) NA))
comp <- comp[order(-abs(comp$mean_log2FC)),]
write.csv(comp, file.path(out, "composition_C_vs_A_paired.csv"), row.names=FALSE)
options(width=250); cat("\n== Cell-type composition, C vs A (log2 ratio per subject) ==\n"); print(comp, row.names=FALSE)

## ---- pseudobulk edgeR: ~ subject + condition ----
de_types <- c("CD4_naive_T","CD4_memory_T","Treg","MAIT","CD8_TEM","NK","NK_CD56bright","B_cells","Classical_Mono","Basophils")
counts <- LayerData(obj, assay="RNA", layer="counts"); meta <- obj@meta.data
summ <- list(); tops <- list()
for (ct in de_types) {
  cells <- rownames(meta)[meta$celltype == ct]
  grp <- factor(meta[cells, "sample"])
  ncell <- table(grp)
  mm <- sparse.model.matrix(~0 + grp); colnames(mm) <- levels(grp)
  pb <- as.matrix(counts[, cells] %*% mm)
  sm <- smeta[colnames(pb), ]; sm$subject <- factor(sm$subject); sm$condition <- factor(sm$condition, levels=c("A","C"))
  y <- DGEList(pb, samples=sm)
  design <- model.matrix(~ subject + condition, data=sm)
  keep <- filterByExpr(y, design=design)
  y <- normLibSizes(y[keep, , keep.lib.sizes=FALSE])
  y <- estimateDisp(y, design, robust=TRUE)
  fit <- glmQLFit(y, design, robust=TRUE)
  tt <- topTags(glmQLFTest(fit, coef="conditionC"), n=Inf)$table
  tt$gene <- rownames(tt); tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]
  write.csv(tt, file.path(out, "edgeR", paste0(ct, "_C_vs_A_edgeR.csv")), row.names=FALSE)
  png(file.path(out, "MDS", paste0(ct, "_MDS.png")), width=900, height=800, res=150)
  plotMDS(y, labels=paste(sm$subject, sm$condition), col=ifelse(sm$condition=="C","red","blue"), main=ct); dev.off()
  summ[[ct]] <- data.frame(celltype=ct, min_cells_per_sample=min(ncell), total_cells=length(cells), genes_tested=nrow(tt), BCV=round(sqrt(y$common.dispersion),3),
    FDR05=sum(tt$FDR<0.05), up_FDR05=sum(tt$FDR<0.05 & tt$logFC>0), down_FDR05=sum(tt$FDR<0.05 & tt$logFC<0), FDR10=sum(tt$FDR<0.1), P001=sum(tt$PValue<0.001))
  t5 <- head(tt, 8); tops[[ct]] <- paste(sprintf("%s(%+.2f)", t5$gene, t5$logFC), collapse=", ")
  cat("edgeR done:", ct, "\n")
}
S <- do.call(rbind, summ); write.csv(S, file.path(out, "edgeR_summary.csv"), row.names=FALSE)
cat("\n== Pseudobulk edgeR (paired ~subject+condition), C vs A ==\n"); print(S, row.names=FALSE)
cat("\n== Top 8 genes by p-value, log2FC C vs A ==\n"); for (ct in names(tops)) cat(sprintf("%-15s %s\n", ct, tops[[ct]]))

## ---- Seurat FindMarkers (cell-level, secondary) ----
fm_summ <- list()
for (ct in de_types) {
  sub <- subset(obj, subset = celltype == ct)
  fm <- FindMarkers(sub, ident.1="C", ident.2="A", group.by="condition", test.use="wilcox", min.pct=0.1, logfc.threshold=0.1, verbose=FALSE)
  fm$gene <- rownames(fm); fm <- fm[, c("gene", setdiff(colnames(fm), "gene"))]
  write.csv(fm, file.path(out, "seurat_FindMarkers", paste0(ct, "_C_vs_A_FindMarkers.csv")), row.names=FALSE)
  er <- read.csv(file.path(out, "edgeR", paste0(ct, "_C_vs_A_edgeR.csv")))
  sigE <- er$gene[er$FDR<0.05]; sigF <- fm$gene[fm$p_val_adj<0.05]
  fm_summ[[ct]] <- data.frame(celltype=ct, FindMarkers_padj05=length(sigF), edgeR_FDR05=length(sigE), overlap=length(intersect(sigE, sigF)))
}
FS <- do.call(rbind, fm_summ); write.csv(FS, file.path(out, "FindMarkers_vs_edgeR_summary.csv"), row.names=FALSE)
cat("\n== FindMarkers (cell-level) vs edgeR (pseudobulk) ==\n"); print(FS, row.names=FALSE)

saveRDS(obj, file.path(out, "obj_celltyped.rds"))
cat("Done.\n")
