suppressPackageStartupMessages({ library(Seurat); library(SoupX); library(edgeR); library(Matrix); library(dplyr) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/05b_soupx"; for (d in c("edgeR","soup")) dir.create(file.path(out,d), recursive=TRUE, showWarnings=FALSE)
set.seed(1234)
obj <- readRDS("results/05_DE/obj_celltyped.rds")
ss <- read.csv("sample_sheet.csv", stringsAsFactors=FALSE)
counts <- LayerData(obj, assay="RNA", layer="counts")
rd <- function(f) { m <- Read10X_h5(f); if (is.list(m)) m <- m[["Gene Expression"]]; m }
neut <- c("MMP9","CHI3L1","S100A8","S100A9","LTF","LCN2","CAMP","MPO","ELANE","CSF3R","FCGR3B","CXCL8")
ig <- c("JCHAIN","IGHA1","IGHG1","MZB1")

## ---- SoupX per sample ----
corr <- list(); rho_tab <- list()
for (i in seq_len(nrow(ss))) {
  s <- ss$sample[i]
  cells <- colnames(obj)[obj$sample == s]
  toc <- counts[, cells]; colnames(toc) <- sub(paste0("^", s, "_"), "", cells)
  raw <- rd(file.path("data", paste0(sub("filtered", "raw", ss$file[i]), ".h5")))
  raw <- raw[rownames(toc), ]
  sc <- SoupChannel(raw, toc, calcSoupProfile=FALSE)
  sc <- estimateSoup(sc, soupRange=c(0, 100))
  clus <- setNames(as.character(obj$h_clusters[cells]), colnames(toc))
  sc <- setClusters(sc, clus)
  method <- "auto"
  sc2 <- tryCatch(autoEstCont(sc, doPlot=FALSE, verbose=FALSE), error=function(e) { message(s, ": autoEstCont failed (", conditionMessage(e), ") -> manual"); NULL })
  if (is.null(sc2)) {
    gl <- list(NEUT=intersect(neut, rownames(toc)), IG=intersect(ig, rownames(toc)))
    ute <- estimateNonExpressingCells(sc, nonExpressedGeneList=gl, clusters=clus)
    sc2 <- calculateContaminationFraction(sc, gl, useToEst=ute, verbose=FALSE); method <- "manual"
  }
  rho <- mean(sc2$metaData$rho)
  sp <- sc2$soupProfile[order(-sc2$soupProfile$est), ]
  write.csv(head(sp, 100), file.path(out, "soup", paste0(s, "_soup_top100.csv")))
  adj <- adjustCounts(sc2, roundToInt=TRUE, verbose=0)
  colnames(adj) <- cells
  corr[[s]] <- adj
  rho_tab[[s]] <- data.frame(sample=s, subject=ss$subject[i], condition=ss$condition[i], rho_pct=round(100*rho, 2), method=method,
    MMP9_soup_rank=match("MMP9", rownames(sp)), S100A9_soup_rank=match("S100A9", rownames(sp)), top10_soup=paste(rownames(sp)[1:10], collapse=","))
  cat("SoupX done:", s, " rho =", round(rho, 4), "(", method, ")\n")
}
R <- do.call(rbind, rho_tab); write.csv(R, file.path(out, "soupx_contamination.csv"), row.names=FALSE)
options(width=250); cat("\n== SoupX contamination per sample ==\n"); print(R, row.names=FALSE)

cm <- do.call(cbind, corr)[rownames(counts), colnames(obj)]
obj[["SOUPX"]] <- CreateAssay5Object(counts=cm)

## ---- paired pseudobulk edgeR on corrected counts ----
smeta <- unique(obj@meta.data[, c("sample","subject","condition")]); rownames(smeta) <- smeta$sample
meta <- obj@meta.data
de_types <- c("CD4_naive_T","CD4_memory_T","Treg","MAIT","CD8_TEM","NK","NK_CD56bright","B_cells","Classical_Mono","Basophils")
summ <- list(); tops <- list(); after <- list(); before <- list()
for (ct in de_types) {
  cells <- rownames(meta)[meta$celltype == ct]
  grp <- factor(meta[cells, "sample"]); mm <- sparse.model.matrix(~0 + grp); colnames(mm) <- levels(grp)
  pb <- as.matrix(cm[, cells] %*% mm)
  sm <- smeta[colnames(pb), ]; sm$subject <- factor(sm$subject); sm$condition <- factor(sm$condition, levels=c("A","C"))
  y <- DGEList(pb, samples=sm); design <- model.matrix(~ subject + condition, data=sm)
  y <- normLibSizes(y[filterByExpr(y, design=design), , keep.lib.sizes=FALSE])
  y <- estimateDisp(y, design, robust=TRUE); fit <- glmQLFit(y, design, robust=TRUE)
  tt <- topTags(glmQLFTest(fit, coef="conditionC"), n=Inf)$table; tt$gene <- rownames(tt); tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]
  write.csv(tt, file.path(out, "edgeR", paste0(ct, "_C_vs_A_edgeR_soupx.csv")), row.names=FALSE)
  after[[ct]] <- tt; before[[ct]] <- read.csv(file.path("results/05_DE/edgeR", paste0(ct, "_C_vs_A_edgeR.csv")))
  summ[[ct]] <- data.frame(celltype=ct, genes_tested=nrow(tt), FDR05_before=sum(before[[ct]]$FDR<0.05), FDR05_after=sum(tt$FDR<0.05),
    up_after=sum(tt$FDR<0.05 & tt$logFC>0), down_after=sum(tt$FDR<0.05 & tt$logFC<0), FDR10_after=sum(tt$FDR<0.1), BCV=round(sqrt(y$common.dispersion),3))
  t8 <- head(tt, 8); tops[[ct]] <- paste(sprintf("%s(%+.2f)", t8$gene, t8$logFC), collapse=", ")
}
S <- do.call(rbind, summ); write.csv(S, file.path(out, "edgeR_soupx_summary.csv"), row.names=FALSE)
cat("\n== Pseudobulk edgeR after SoupX ==\n"); print(S, row.names=FALSE)
cat("\n== Top 8 genes after SoupX (log2FC C vs A) ==\n"); for (ct in names(tops)) cat(sprintf("%-15s %s\n", ct, tops[[ct]]))

## ---- before/after for key genes ----
gk <- c("MMP9","S100A9","S100A8","CHI3L1","LYZ","CCL24","JCHAIN","SOCS3","SOCS1","CISH","BCL3","SBNO2","PIM1","JAK3","LDLR","ZNRF1","MT1G","IFI6")
ck <- c("CD4_naive_T","CD4_memory_T","Treg","CD8_TEM","NK","B_cells","Classical_Mono")
fmt <- function(tt, g) { r <- tt[tt$gene == g, ]; if (nrow(r) == 0) "  NA" else sprintf("%+.2f%s", r$logFC[1], ifelse(r$FDR[1] < 0.05, "*", " ")) }
mk <- function(L) { m <- sapply(ck, function(ct) sapply(gk, function(g) fmt(L[[ct]], g))); m }
B <- mk(before); A <- mk(after)
write.csv(B, file.path(out, "keygenes_before.csv")); write.csv(A, file.path(out, "keygenes_after.csv"))
cat("\n== Key genes BEFORE SoupX: log2FC C vs A (* FDR<0.05) ==\n"); print(noquote(B))
cat("\n== Key genes AFTER SoupX ==\n"); print(noquote(A))

saveRDS(obj, file.path(out, "obj_soupx.rds"))
cat("Done.\n")
