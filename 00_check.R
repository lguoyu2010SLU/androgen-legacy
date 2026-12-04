pk <- c("Seurat","SeuratObject","hdf5r","dplyr","ggplot2","patchwork","SingleR","celldex","scDblFinder","SingleCellExperiment","edgeR","limma","fgsea","msigdbr","harmony")
for (p in pk) cat(sprintf("%-22s %s\n", p, if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "MISSING"))
if (requireNamespace("celldex", quietly=TRUE)) {
  ok <- tryCatch({ r <- celldex::MonacoImmuneData(); r2 <- celldex::HumanPrimaryCellAtlasData(); "OK (cached for compute nodes)" }, error=function(e) paste("FAILED:", conditionMessage(e)))
  cat("celldex download:", ok, "\n")
}

