suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(Matrix) })
setwd("/home/gling/scRNA_h_Claude")
ref <- readRDS("results/05b_soupx/obj_soupx.rds"); q <- readRDS("results/08_eugonadal/S99_annotated.rds")
genes <- c("MMP9","MT1G","ACE","ADAMDEC1","IL21R","IL6","IL1B","CCL20","PTGS2","TNFAIP3","NFKBIA","SOCS3","CISH","BCL3","LDLR")
pb <- function(o, ct) { m <- o@meta.data; cells <- rownames(m)[m$celltype == ct]; g <- factor(as.character(m[cells, "sample"]))
  mm <- sparse.model.matrix(~0 + g); colnames(mm) <- levels(g); as.matrix(LayerData(o, assay="RNA", layer="counts")[, cells] %*% mm) }
ord <- c("26S01_1","26S01_3","26S02_1","26S02_3","26S05_1","26S05_3","S99_A","S99_C")
options(width=200)
for (ct in c("Classical_Mono","CD4_memory_T","CD4_naive_T")) {
  a <- pb(ref, ct); b <- pb(q, ct); gs <- intersect(rownames(a), rownames(b))
  l <- cpm(normLibSizes(DGEList(cbind(a[gs, ], b[gs, ]))), log=TRUE, prior.count=2)
  cat("\n==", ct, "log2CPM (_1/_A untreated; _3/_C testosterone) ==\n"); print(round(l[intersect(genes, rownames(l)), ord], 2)) }
