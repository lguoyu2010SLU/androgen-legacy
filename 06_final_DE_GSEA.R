suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(fgsea); library(msigdbr); library(data.table); library(dplyr); library(ggplot2) })
setwd("/home/gling/scRNA_h_Claude")
out5 <- "results/05c_DE_final"; out6 <- "results/06_GSEA"; for (d in c(out5, out6)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
set.seed(1234)
obj <- readRDS("results/05b_soupx/obj_soupx.rds")
raw <- LayerData(obj, assay="RNA", layer="counts"); cor <- LayerData(obj, assay="SOUPX", layer="counts"); meta <- obj@meta.data
de_types <- c("CD4_naive_T","CD4_memory_T","Treg","MAIT","CD8_TEM","NK","NK_CD56bright","B_cells","Classical_Mono","Basophils")

## ---- 5c: original edgeR minus SoupX-flagged ambient genes ----
final <- list(); s5 <- list(); tops <- list(); chk <- list()
cg <- c("MMP9","S100A9","S100A8","CHI3L1","CCL24","LYZ","JCHAIN","SOCS3","SOCS1","BCL3","SBNO2","LDLR","ZNRF1")
for (ct in de_types) {
  cells <- rownames(meta)[meta$celltype == ct]
  rr <- Matrix::rowSums(raw[, cells]); cc <- Matrix::rowSums(cor[, cells])
  tt <- read.csv(file.path("results/05_DE/edgeR", paste0(ct, "_C_vs_A_edgeR.csv")))
  tt$soup_retained <- round(as.numeric(cc[tt$gene] / rr[tt$gene]), 3)
  tt$ambient_flag <- tt$soup_retained < 0.5
  tt$FDR_unfiltered <- tt$FDR
  f <- tt[!tt$ambient_flag, ]; f$FDR <- p.adjust(f$PValue, "BH")
  write.csv(tt, file.path(out5, paste0(ct, "_edgeR_with_ambient_flags.csv")), row.names=FALSE)
  write.csv(f, file.path(out5, paste0(ct, "_C_vs_A_final.csv")), row.names=FALSE)
  final[[ct]] <- f
  s5[[ct]] <- data.frame(celltype=ct, tested=nrow(tt), ambient_flagged=sum(tt$ambient_flag), sig_removed_as_ambient=sum(tt$ambient_flag & tt$FDR_unfiltered<0.05),
    FDR05_final=sum(f$FDR<0.05), up=sum(f$FDR<0.05 & f$logFC>0), down=sum(f$FDR<0.05 & f$logFC<0), FDR10_final=sum(f$FDR<0.1))
  t8 <- head(f[order(f$PValue), ], 10); tops[[ct]] <- paste(sprintf("%s(%+.2f)", t8$gene, t8$logFC), collapse=", ")
  chk[[ct]] <- sapply(cg, function(g) { r <- tt[tt$gene == g, ]; if (nrow(r) == 0) "  -  " else sprintf("%.2f%s", r$soup_retained, ifelse(r$ambient_flag, "x", " ")) })
}
S5 <- do.call(rbind, s5); write.csv(S5, file.path(out5, "final_DE_summary.csv"), row.names=FALSE)
options(width=250)
cat("\n== Final DE (original edgeR, SoupX-flagged ambient genes removed, FDR recomputed) ==\n"); print(S5, row.names=FALSE)
cat("\n== Top 10 final genes per cell type (log2FC C vs A) ==\n"); for (ct in names(tops)) cat(sprintf("%-15s %s\n", ct, tops[[ct]]))
cat("\n== Fraction of counts kept by SoupX (x = flagged ambient, removed) ==\n"); print(noquote(do.call(cbind, chk)))

## ---- 6: GSEA (fgsea) ----
gs <- function(col, sub=NULL) { d <- msigdbr(species="Homo sapiens", collection=col, subcollection=sub); lapply(split(d$gene_symbol, d$gs_name), unique) }
sets <- list(HALLMARK=gs("H"), REACTOME=gs("C2", "CP:REACTOME"), GOBP=gs("C5", "GO:BP"))
allres <- list()
for (ct in de_types) {
  f <- final[[ct]]
  st <- sign(f$logFC) * -log10(f$PValue) + f$logFC * 1e-6; names(st) <- f$gene
  st <- sort(st[!duplicated(names(st))], decreasing=TRUE)
  for (coll in names(sets)) {
    r <- fgseaMultilevel(sets[[coll]], st, minSize=15, maxSize=500, eps=0, nproc=4)
    r$celltype <- ct; r$collection <- coll; r <- r[order(r$pval), ]
    fwrite(r, file.path(out6, paste0(ct, "_", coll, "_fgsea.csv")), sep=",", sep2=c("", ";", ""))
    allres[[paste(ct, coll)]] <- r
  }
  cat("GSEA done:", ct, "\n")
}
A <- rbindlist(allres); fwrite(A, file.path(out6, "ALL_fgsea_results.csv"), sep=",", sep2=c("", ";", ""))
short <- function(x) substr(sub("^(HALLMARK|REACTOME|GOBP)_", "", x), 1, 55)

cat("\n== HALLMARK (padj<0.05): NES, + = up in C ==\n")
for (ct in de_types) { h <- A[celltype==ct & collection=="HALLMARK" & padj<0.05][order(-NES)]
  cat(sprintf("%-15s %s\n", ct, if (nrow(h)) paste(sprintf("%s(%+.2f)", short(h$pathway), h$NES), collapse=", ") else "none")) }
for (coll in c("REACTOME","GOBP")) {
  cat(sprintf("\n== %s top 5 up / down (padj<0.05) ==\n", coll))
  for (ct in de_types) { h <- A[celltype==ct & collection==coll & padj<0.05]
    up <- head(h[NES>0][order(pval)], 5); dn <- head(h[NES<0][order(pval)], 5)
    cat(sprintf("%-15s UP: %s\n%-15s DN: %s\n", ct, if (nrow(up)) paste(sprintf("%s(%.2f)", short(up$pathway), up$NES), collapse="; ") else "none", "", if (nrow(dn)) paste(sprintf("%s(%.2f)", short(dn$pathway), dn$NES), collapse="; ") else "none")) } }

## ---- Hallmark dot plot (publication PDF) ----
H <- A[collection=="HALLMARK"]; keep <- unique(H[padj<0.05]$pathway)
if (length(keep)) {
  H <- H[pathway %in% keep]; H$pw <- short(H$pathway); H$celltype <- factor(H$celltype, levels=de_types)
  ord <- H[, .(m=mean(NES)), by=pw][order(m)]$pw; H$pw <- factor(H$pw, levels=ord)
  H$sig <- ifelse(H$padj < 0.05, "padj < 0.05", "n.s.")
  p <- ggplot(H, aes(celltype, pw)) + geom_point(aes(size=-log10(padj), fill=NES, color=sig), shape=21, stroke=0.6) +
    scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0, name="NES (C vs A)") +
    scale_color_manual(values=c("padj < 0.05"="black", "n.s."="grey85"), name=NULL) + scale_size_continuous(range=c(1, 6), name="-log10 padj") +
    labs(x=NULL, y=NULL, title="Hallmark GSEA, condition C vs A (paired pseudobulk)") + theme_classic(base_size=9) +
    theme(axis.text.x=element_text(angle=45, hjust=1, color="black"), axis.text.y=element_text(color="black"), plot.title=element_text(face="bold", size=10))
  ggsave(file.path(out6, "Hallmark_GSEA_dotplot.pdf"), p, width=8, height=0.25*length(keep) + 2.5)
}
cat("Done.\n")
