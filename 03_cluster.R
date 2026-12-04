suppressPackageStartupMessages({ library(Seurat); library(harmony); library(dplyr); library(ggplot2); library(patchwork) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/03_cluster"; dir.create(out, recursive=TRUE, showWarnings=FALSE)
set.seed(1234)
obj <- readRDS("results/02_filter/obj_filtered.rds")

obj <- NormalizeData(obj, normalization.method="LogNormalize", scale.factor=10000)
obj <- FindVariableFeatures(obj, selection.method="vst", nfeatures=2000)
obj <- ScaleData(obj, vars.to.regress="percent.mt")
obj <- RunPCA(obj, npcs=50, verbose=FALSE)
ggsave(file.path(out, "elbow.png"), ElbowPlot(obj, ndims=50), width=6, height=4, dpi=150)
dims <- 1:30

# Unintegrated
obj <- FindNeighbors(obj, reduction="pca", dims=dims, graph.name=c("un_nn","un_snn"))
obj <- FindClusters(obj, graph.name="un_snn", resolution=0.5, cluster.name="un_clusters")
obj <- RunUMAP(obj, reduction="pca", dims=dims, reduction.name="umap_un")

# Harmony on subject
obj <- RunHarmony(obj, group.by.vars="subject", reduction.use="pca", dims.use=dims, reduction.save="harmony")
obj <- FindNeighbors(obj, reduction="harmony", dims=dims, graph.name=c("h_nn","h_snn"))
obj <- FindClusters(obj, graph.name="h_snn", resolution=c(0.5, 0.8), cluster.name=c("h_clusters","h_clusters_0.8"))
obj <- RunUMAP(obj, reduction="harmony", dims=dims, reduction.name="umap_h")

for (r in c("umap_un","umap_h")) {
  cl <- if (r=="umap_un") "un_clusters" else "h_clusters"
  p <- DimPlot(obj, reduction=r, group.by="subject", shuffle=TRUE, raster=FALSE, pt.size=0.1) + DimPlot(obj, reduction=r, group.by="condition", shuffle=TRUE, raster=FALSE, pt.size=0.1) + DimPlot(obj, reduction=r, group.by=cl, label=TRUE, raster=FALSE, pt.size=0.1) + NoLegend()
  ggsave(file.path(out, paste0(r, "_subject_condition_clusters.png")), p, width=21, height=6.5, dpi=150)
}
ggsave(file.path(out, "umap_h_split_by_sample.png"), DimPlot(obj, reduction="umap_h", group.by="h_clusters", split.by="sample", ncol=3, raster=FALSE, pt.size=0.1, label=TRUE) + NoLegend(), width=18, height=12, dpi=150)

mk <- intersect(c("CD3E","CD4","CD8A","CCR7","IL7R","FOXP3","KLRB1","NKG7","GNLY","MS4A1","CD79A","CD14","LYZ","FCGR3A","FCER1A","CLEC10A","LILRA4","PPBP","CD34","MKI67"), rownames(obj))
ggsave(file.path(out, "umap_h_markers.png"), FeaturePlot(obj, mk, reduction="umap_h", ncol=5, raster=TRUE, order=TRUE), width=22, height=4.4*ceiling(length(mk)/5), dpi=120)
ggsave(file.path(out, "dotplot_h_clusters.png"), DotPlot(obj, features=mk, group.by="h_clusters") + RotatedAxis(), width=12, height=8, dpi=150)

pct <- function(cl) round(100*prop.table(table(obj@meta.data[[cl]], obj$subject), 1), 1)
options(width=200)
cat("\n== Unintegrated clusters: % cells from each subject (row = cluster) ==\n"); print(pct("un_clusters"))
cat("\n== Harmony clusters: % cells from each subject ==\n"); print(pct("h_clusters"))
cat("\n== Harmony clusters: cell counts by sample ==\n"); print(table(obj$h_clusters, obj$sample))
write.csv(as.data.frame.matrix(table(obj$h_clusters, obj$sample)), file.path(out, "h_clusters_by_sample.csv"))
cat("\nMarkers found in panel:", paste(mk, collapse=", "), "\n")

saveRDS(obj, file.path(out, "obj_clustered.rds"))
cat("Done.\n")
