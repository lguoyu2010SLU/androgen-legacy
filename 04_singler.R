suppressPackageStartupMessages({ library(Seurat); library(SingleR); library(SummarizedExperiment); library(BiocParallel); library(dplyr); library(ggplot2) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/04_annot"; dir.create(out, recursive=TRUE, showWarnings=FALSE)
set.seed(1234)
obj <- readRDS("results/03_cluster/obj_clustered.rds")
Idents(obj) <- "h_clusters"
mon <- readRDS("ref/monaco_ref.rds"); hpca <- readRDS("ref/hpca_ref.rds")
mat <- LayerData(obj, assay="RNA", layer="data")
cat("Genes shared with Monaco:", length(intersect(rownames(mat), rownames(mon))), "\n")
bp <- MulticoreParam(8)

# per-cell
pc_main <- SingleR(test=mat, ref=mon, labels=mon$label.main, BPPARAM=bp)
pc_fine <- SingleR(test=mat, ref=mon, labels=mon$label.fine, BPPARAM=bp)
obj$monaco_main <- pc_main$pruned.labels
obj$monaco_fine <- pc_fine$pruned.labels
# per-cluster
cl <- obj$h_clusters
cm <- SingleR(test=mat, ref=mon, labels=mon$label.main, clusters=cl, BPPARAM=bp)
cf <- SingleR(test=mat, ref=mon, labels=mon$label.fine, clusters=cl, BPPARAM=bp)
ch <- SingleR(test=mat, ref=hpca, labels=hpca$label.main, clusters=cl, BPPARAM=bp)

maj <- function(lab) { t <- table(cl, lab); data.frame(cluster=rownames(t), top=colnames(t)[apply(t,1,which.max)], pct=round(100*apply(t,1,max)/rowSums(t),1)) }
mf <- maj(obj$monaco_fine)
summ <- data.frame(cluster=rownames(cm), n=as.vector(table(cl)[rownames(cm)]), clust_monaco_main=cm$labels, clust_monaco_fine=cf$labels, clust_hpca=ch$labels)
summ <- left_join(summ, mf %>% rename(cell_majority_fine=top, pct_cells=pct), by="cluster")
summ <- summ[order(as.numeric(summ$cluster)),]
write.csv(summ, file.path(out, "cluster_annotation_summary.csv"), row.names=FALSE)
options(width=250); cat("\n== Cluster annotation summary ==\n"); print(summ, row.names=FALSE)

obj$cluster_monaco_main <- unname(setNames(cm$labels, rownames(cm))[as.character(cl)])
obj$cluster_monaco_fine <- unname(setNames(cf$labels, rownames(cf))[as.character(cl)])
saveRDS(list(pc_main=pc_main, pc_fine=pc_fine, cm=cm, cf=cf, ch=ch), file.path(out, "singler_results.rds"))

p <- DimPlot(obj, reduction="umap_h", group.by="cluster_monaco_fine", label=TRUE, repel=TRUE, raster=FALSE, pt.size=0.1, label.size=3) + NoLegend()
ggsave(file.path(out, "umap_cluster_monaco_fine.png"), p, width=11, height=9, dpi=150)
p <- DimPlot(obj, reduction="umap_h", group.by="monaco_fine", raster=FALSE, pt.size=0.1)
ggsave(file.path(out, "umap_percell_monaco_fine.png"), p, width=14, height=9, dpi=150)

# markers for every cluster (subsampled for speed)
mk <- FindAllMarkers(obj, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.5, max.cells.per.ident=500, random.seed=1234, verbose=FALSE)
write.csv(mk, file.path(out, "cluster_markers_all.csv"), row.names=FALSE)
top <- mk %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>% slice_max(avg_log2FC, n=10) %>% summarise(top_markers=paste(gene, collapse=", "))
cat("\n== Top 10 markers per cluster ==\n"); for (i in seq_len(nrow(top))) cat(sprintf("%-3s %s\n", top$cluster[i], top$top_markers[i]))

saveRDS(obj, file.path(out, "obj_annotated.rds"))
cat("Done.\n")
