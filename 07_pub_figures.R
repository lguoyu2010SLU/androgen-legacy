## Publication figures: human PBMC scRNA-seq, Testosterone (C) vs Baseline (A), 3 paired subjects
suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(Matrix); library(fgsea); library(msigdbr)
  library(data.table); library(dplyr); library(ggplot2); library(ggrepel); library(patchwork) })
setwd("/home/gling/scRNA_h_Claude")
out <- "pub_PDF"; dir.create(out, showWarnings=FALSE)
set.seed(1234)

## ---------------- settings ----------------
COND_LAB <- c(A="Baseline", C="Testosterone")
COND_COL <- c(Baseline="#3b6fb6", Testosterone="#d0402b")
SUBJ_COL <- c(S01="#1b9e77", S02="#7570b3", S05="#d95f02")
TH <- theme_classic(base_size=8, base_family="Helvetica") +
  theme(axis.text=element_text(color="black"), plot.title=element_text(face="bold", size=9),
        strip.background=element_blank(), strip.text=element_text(face="bold", size=8))
sv <- function(p, f, w, h) { ggsave(file.path(out, f), p, width=w, height=h, device="pdf"); cat("  saved", f, "\n") }
short <- function(x) gsub("_", " ", sub("^(HALLMARK|REACTOME|GOBP)_", "", x))
de_types <- c("CD4_naive_T","CD4_memory_T","Treg","MAIT","CD8_TEM","NK","NK_CD56bright","B_cells","Classical_Mono","Basophils")
nice <- c(CD4_naive_T="CD4 naive T", CD4_memory_T="CD4 memory T", Treg="Treg", MAIT="MAIT", CD8_TEM="CD8 effector memory T",
          NK="NK CD56dim", NK_CD56bright="NK CD56bright", B_cells="B cells", Classical_Mono="Classical monocytes", Basophils="Basophils")

## ---------------- data ----------------
obj <- readRDS("results/05b_soupx/obj_soupx.rds"); DefaultAssay(obj) <- "RNA"
obj$cond <- factor(unname(COND_LAB[as.character(obj$condition)]), levels=COND_LAB)
major <- c("4"="CD4 naive T","13"="CD4 naive T","1"="CD4 memory T","11"="CD4 memory T","8"="Treg","7"="MAIT","2"="CD8 effector memory T","10"="Other T",
           "0"="NK CD56dim","12"="NK CD56dim","15"="NK CD56dim","9"="NK CD56bright","6"="B cells","19"="Plasmablasts",
           "3"="Monocytes","14"="Monocytes","5"="Basophils","16"="Neutrophils","18"="pDC","17"="Platelets")
lv <- c("CD4 naive T","CD4 memory T","Treg","MAIT","CD8 effector memory T","Other T","NK CD56dim","NK CD56bright","B cells","Plasmablasts","Monocytes","Basophils","Neutrophils","pDC","Platelets")
pal <- c("CD4 naive T"="#9ecae1","CD4 memory T"="#3182bd","Treg"="#08519c","MAIT"="#41ab5d","CD8 effector memory T"="#006d2c","Other T"="#bdbdbd",
         "NK CD56dim"="#807dba","NK CD56bright"="#3f007d","B cells"="#fd8d3c","Plasmablasts"="#a63603","Monocytes"="#e31a1c","Basophils"="#8c510a",
         "Neutrophils"="#fb9a99","pDC"="#f781bf","Platelets"="#4d4d4d")
obj$major <- factor(unname(major[as.character(obj$h_clusters)]), levels=lv)
meta <- obj@meta.data
smeta <- unique(meta[, c("sample","subject","condition")]); smeta$sample <- as.character(smeta$sample); rownames(smeta) <- smeta$sample
counts <- LayerData(obj, assay="RNA", layer="counts")

DE <- lapply(setNames(de_types, de_types), function(ct) read.csv(file.path("results/05c_DE_final", paste0(ct, "_C_vs_A_final.csv"))))
A <- fread("results/06_GSEA/ALL_fgsea_results.csv")
Hd <- msigdbr(species="Homo sapiens", collection="H"); H <- lapply(split(Hd$gene_symbol, Hd$gs_name), unique)

pb_cache <- list()
pbcpm <- function(ct) {
  if (!is.null(pb_cache[[ct]])) return(pb_cache[[ct]])
  cells <- rownames(meta)[meta$celltype == ct]
  grp <- factor(as.character(meta[cells, "sample"])); mm <- sparse.model.matrix(~0 + grp); colnames(mm) <- levels(grp)
  pb <- as.matrix(counts[, cells] %*% mm); sm <- smeta[colnames(pb), ]
  y <- DGEList(pb); y <- normLibSizes(y[filterByExpr(y, group=sm$condition), , keep.lib.sizes=FALSE])
  r <- list(lcpm=cpm(y, log=TRUE, prior.count=1), sm=sm); pb_cache[[ct]] <<- r; r
}
stats_for <- function(ct) { f <- DE[[ct]]; st <- sign(f$logFC) * -log10(f$PValue) + f$logFC * 1e-6; names(st) <- f$gene; sort(st[!duplicated(names(st))], decreasing=TRUE) }
gs_row <- function(ct, pw) A[celltype == ct & pathway == pw]

## ================= FIGURE 1: atlas =================
cat("Figure 1\n")
n <- table(obj$major); lab_n <- setNames(paste0(names(n), " (n=", format(as.vector(n), big.mark=","), ")"), names(n))
rd <- c(1500, 1500)
p1a <- DimPlot(obj, reduction="umap_h", group.by="major", cols=pal, label=TRUE, repel=TRUE, label.size=2.4, raster=TRUE, raster.dpi=rd, pt.size=1.2) +
  scale_color_manual(values=pal, labels=lab_n, name=NULL) + guides(color=guide_legend(override.aes=list(size=2.5), ncol=1)) +
  labs(title="PBMC cell types (53,724 cells, 3 subjects x 2 conditions)", x="UMAP 1", y="UMAP 2") + TH + theme(legend.text=element_text(size=6.5), legend.key.size=unit(0.3, "cm"))
sv(p1a, "Fig1a_UMAP_celltypes.pdf", 7, 5)
p1b <- DimPlot(obj, reduction="umap_h", group.by="major", split.by="cond", cols=pal, raster=TRUE, raster.dpi=rd, pt.size=1.2) +
  labs(title="Cell types by condition", x="UMAP 1", y="UMAP 2") + TH + NoLegend()
sv(p1b, "Fig1b_UMAP_by_condition.pdf", 7, 3.6)
mk <- intersect(c("CD3E","CD4","CCR7","LRRN3","IL7R","CD40LG","FOXP3","IL2RA","CXCR6","CCR6","KLRB1","CD8A","GZMH","ZNF683","FCGR3A","KLRF1","NCAM1","KIT",
                  "MS4A1","CD79A","PAX5","JCHAIN","MZB1","CD14","LYZ","CD163","CPA3","GATA2","CLC","CSF3R","CXCL8","LILRA4","LRRC26","GP1BB","MPL"), rownames(obj))
p1c <- DotPlot(obj, features=mk, cols=c("grey90", "#08306b"), dot.scale=3.5, group.by="major") + scale_y_discrete(limits=rev(lv)) +
  labs(title="Canonical markers", x=NULL, y=NULL) + TH +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, face="italic", size=6.5), axis.text.y=element_text(size=7), legend.text=element_text(size=6), legend.title=element_text(size=6.5))
sv(p1c, "Fig1c_DotPlot_markers.pdf", 8.5, 4)
tb <- as.data.frame(table(sample=as.character(obj$sample), major=obj$major))
tb$pct <- 100 * tb$Freq / ave(tb$Freq, tb$sample, FUN=sum); tb$subject <- smeta[as.character(tb$sample), "subject"]
tb$cond <- factor(unname(COND_LAB[smeta[as.character(tb$sample), "condition"]]), levels=COND_LAB)
tb$x <- factor(paste(tb$subject, tb$cond), levels=as.vector(t(outer(sort(unique(tb$subject)), COND_LAB, paste))))
p1d <- ggplot(tb, aes(x, pct, fill=major)) + geom_col(width=0.8, color="white", linewidth=0.1) + scale_fill_manual(values=pal, name=NULL) +
  scale_y_continuous(expand=c(0, 0)) + labs(title="Composition by sample", x=NULL, y="% of PBMC") + TH +
  theme(axis.text.x=element_text(angle=45, hjust=1), legend.text=element_text(size=6), legend.key.size=unit(0.3, "cm"))
sv(p1d, "Fig1d_composition_stacked.pdf", 4.5, 4)

## ================= FIGURE 2: composition, paired =================
cat("Figure 2\n")
p2 <- ggplot(tb, aes(cond, pct, group=subject)) + geom_line(color="grey60", linewidth=0.3) + geom_point(aes(color=subject), size=1.5) +
  facet_wrap(~major, scales="free_y", ncol=5) + scale_color_manual(values=SUBJ_COL, name="Subject") +
  labs(title="Cell-type proportions, paired by subject", x=NULL, y="% of PBMC") + TH + theme(axis.text.x=element_text(angle=30, hjust=1))
sv(p2, "Fig2_composition_paired.pdf", 7.5, 5)

## ================= FIGURE 3: differential expression =================
cat("Figure 3\n")
cnt <- do.call(rbind, lapply(de_types, function(ct) { d <- DE[[ct]]; data.frame(ct=nice[ct], Up=sum(d$FDR < 0.05 & d$logFC > 0), Down=-sum(d$FDR < 0.05 & d$logFC < 0)) }))
cl <- rbind(data.frame(ct=cnt$ct, dir="Up", n=cnt$Up), data.frame(ct=cnt$ct, dir="Down", n=cnt$Down)); cl$ct <- factor(cl$ct, levels=rev(nice[de_types]))
p3a <- ggplot(cl, aes(n, ct, fill=dir)) + geom_col(width=0.7) + geom_vline(xintercept=0, linewidth=0.3) +
  geom_text(aes(label=abs(n), hjust=ifelse(n >= 0, -0.2, 1.2)), size=2.3) + scale_fill_manual(values=c(Up="#b2182b", Down="#2166ac"), name=NULL) +
  scale_x_continuous(expand=expansion(mult=0.15), labels=abs) + labs(title="DEGs, Testosterone vs Baseline (FDR < 0.05)", x="Number of genes", y=NULL) + TH
sv(p3a, "Fig3a_DEG_counts.pdf", 4.5, 3.2)

volc <- function(ct) {
  d <- DE[[ct]]; d$nlp <- -log10(d$PValue)
  d$cls <- ifelse(d$FDR < 0.05 & d$logFC > 0, "Up", ifelse(d$FDR < 0.05 & d$logFC < 0, "Down", "NS"))
  lab <- head(d[order(d$PValue), ], 14)
  thr <- if (any(d$FDR < 0.05)) max(d$PValue[d$FDR < 0.05]) else NA
  m <- min(max(abs(d$logFC)), 5)
  ggplot(d, aes(logFC, nlp)) + geom_point(aes(color=cls), size=0.45, alpha=0.75, stroke=0) +
    scale_color_manual(values=c(Up="#b2182b", Down="#2166ac", NS="grey78")) + geom_vline(xintercept=0, linewidth=0.2, color="grey40") +
    (if (!is.na(thr)) geom_hline(yintercept=-log10(thr), linetype="dashed", linewidth=0.25, color="grey40") else NULL) +
    geom_text_repel(data=lab, aes(label=gene), size=2.1, fontface="italic", max.overlaps=40, segment.size=0.2, min.segment.length=0, box.padding=0.25) +
    scale_x_continuous(limits=c(-m, m), oob=scales::squish) +
    labs(title=nice[ct], subtitle=sprintf("%d up, %d down (FDR < 0.05)", sum(d$cls == "Up"), sum(d$cls == "Down")), x="log2 FC (Testosterone / Baseline)", y="-log10 P") +
    TH + theme(legend.position="none", plot.subtitle=element_text(size=7))
}
vl <- lapply(de_types, volc)
for (i in seq_along(de_types)) sv(vl[[i]], paste0("Fig3_volcano_", de_types[i], ".pdf"), 3.2, 3.2)
sv(wrap_plots(vl, ncol=5), "Fig3b_volcano_all_celltypes.pdf", 15, 6.6)

kg <- intersect(c("SOCS1","SOCS3","CISH","BCL3","SBNO2","PIM1","PIM2","JAK3","ZNRF1","LDLR","HMGCR","SREBF2","FASN","IFI44L","ISG15","RSAD2","MX1",
                  "TNF","NFKBIA","IL1B","CXCL8","MMP9","MT1G","ACE","ADAMDEC1","IL21R"), rownames(obj))
sub <- subset(obj, cells=colnames(obj)[obj$celltype %in% de_types])
sub$grp <- factor(paste(nice[sub$celltype], sub$cond, sep=" | "), levels=as.vector(t(outer(nice[de_types], COND_LAB, paste, sep=" | "))))
p3c <- DotPlot(sub, features=kg, group.by="grp", cols=c("grey90", "#67001f"), dot.scale=3.5) + scale_y_discrete(limits=rev(levels(sub$grp))) +
  labs(title="Key regulated genes by cell type and condition", x=NULL, y=NULL) + TH +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, face="italic", size=6.5), axis.text.y=element_text(size=6.5), legend.text=element_text(size=6), legend.title=element_text(size=6.5))
sv(p3c, "Fig3c_DotPlot_key_genes.pdf", 8, 6)
rm(sub); gc(verbose=FALSE)

## ================= FIGURE 4: GSEA =================
cat("Figure 4\n")
Hs <- A[collection == "HALLMARK"]; keep <- unique(Hs[padj < 0.05]$pathway)
Hs <- Hs[pathway %in% keep]; Hs$pw <- short(Hs$pathway); Hs$ct <- factor(nice[Hs$celltype], levels=nice[de_types])
Hs$pw <- factor(Hs$pw, levels=Hs[, .(m=mean(NES)), by=pw][order(m)]$pw); Hs$sig <- ifelse(Hs$padj < 0.05, "padj < 0.05", "n.s.")
p4a <- ggplot(Hs, aes(ct, pw)) + geom_point(aes(size=-log10(padj), fill=NES, color=sig), shape=21, stroke=0.5) +
  scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0, name="NES") + scale_color_manual(values=c("padj < 0.05"="black", "n.s."="grey85"), name=NULL) +
  scale_size_continuous(range=c(0.8, 5.5), name="-log10 padj") + labs(title="Hallmark GSEA, Testosterone vs Baseline", x=NULL, y=NULL) + TH +
  theme(axis.text.x=element_text(angle=45, hjust=1), axis.text.y=element_text(size=6.5))
sv(p4a, "Fig4a_Hallmark_GSEA_dotplot.pdf", 6.5, 0.17 * length(keep) + 2)

enr <- function(ct, pw) { r <- gs_row(ct, pw)
  plotEnrichment(H[[pw]], stats_for(ct), ticksSize=0.15) +
    labs(title=paste0(nice[ct], ": ", short(pw)), subtitle=sprintf("NES = %.2f, padj = %.1e", r$NES, r$padj), x="Gene rank (up in Testosterone -> down)", y="Enrichment score") +
    TH + theme(plot.title=element_text(size=8), plot.subtitle=element_text(size=7)) }
ep <- list(c("Classical_Mono","HALLMARK_TNFA_SIGNALING_VIA_NFKB"), c("Classical_Mono","HALLMARK_INFLAMMATORY_RESPONSE"), c("Classical_Mono","HALLMARK_IL6_JAK_STAT3_SIGNALING"),
           c("CD4_memory_T","HALLMARK_IL6_JAK_STAT3_SIGNALING"), c("Treg","HALLMARK_IL2_STAT5_SIGNALING"), c("CD4_naive_T","HALLMARK_CHOLESTEROL_HOMEOSTASIS"),
           c("NK","HALLMARK_INTERFERON_ALPHA_RESPONSE"))
el <- lapply(ep, function(x) enr(x[1], x[2]))
sv(wrap_plots(el, ncol=4), "Fig4b_GSEA_enrichment_plots.pdf", 13, 6)

## ================= FIGURE 5: monocyte TNF-alpha / NF-kB =================
cat("Figure 5\n")
TNF <- "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
sv(enr("Classical_Mono", TNF), "Fig5a_Mono_TNFA_GSEA_enrichment.pdf", 3.6, 3)

le_heat <- function(ct, pw, n=30) {
  le <- strsplit(gs_row(ct, pw)$leadingEdge, ";")[[1]]
  d <- DE[[ct]]; d <- head(d[d$gene %in% le, ][order(d$PValue[d$gene %in% le]), ], n)
  P <- pbcpm(ct); g <- intersect(d$gene, rownames(P$lcpm)); M <- P$lcpm[g, , drop=FALSE]; sm <- P$sm
  for (s in unique(sm$subject)) { cc <- rownames(sm)[sm$subject == s]; M[, cc] <- M[, cc] - rowMeans(M[, cc, drop=FALSE]) }
  d <- d[match(g, d$gene), ]; gord <- g[order(d$logFC)]
  df <- as.data.frame(as.table(M)); names(df) <- c("gene", "sample", "z")
  df$gene <- factor(df$gene, levels=gord); df$subject <- sm[as.character(df$sample), "subject"]
  df$cond <- factor(unname(COND_LAB[sm[as.character(df$sample), "condition"]]), levels=COND_LAB)
  lim <- as.numeric(quantile(abs(df$z), 0.98))
  ph <- ggplot(df, aes(subject, gene, fill=z)) + geom_tile(color="white", linewidth=0.2) + facet_grid(~cond) +
    scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", limits=c(-lim, lim), oob=scales::squish, name="logCPM\n(centered\nwithin subject)") +
    labs(x=NULL, y=NULL) + TH + theme(axis.text.y=element_text(face="italic", size=6), axis.line=element_blank(), axis.ticks=element_blank())
  ann <- data.frame(gene=factor(gord, levels=gord), lab=sprintf("%+.2f%s", d$logFC[match(gord, d$gene)], ifelse(d$FDR[match(gord, d$gene)] < 0.05, "*", "")))
  pa <- ggplot(ann, aes(1, gene, label=lab)) + geom_text(size=2.1, hjust=0) + scale_x_continuous(limits=c(1, 2), expand=c(0, 0)) +
    labs(title="log2FC", x=NULL, y=NULL) + theme_void(base_size=7) + theme(plot.title=element_text(size=6.5, hjust=0))
  r <- gs_row(ct, pw)
  (ph | pa) + plot_layout(widths=c(5, 1.1)) + plot_annotation(title=paste0(nice[ct], ": ", short(pw), " (leading edge)"),
    subtitle=sprintf("Pseudobulk, paired; NES = %.2f, padj = %.1e; * FDR < 0.05", r$NES, r$padj),
    theme=theme(plot.title=element_text(face="bold", size=9, family="Helvetica"), plot.subtitle=element_text(size=7, family="Helvetica")))
}
ng <- min(30, length(strsplit(gs_row("Classical_Mono", TNF)$leadingEdge, ";")[[1]]))
sv(le_heat("Classical_Mono", TNF), "Fig5b_Mono_TNFA_leadingedge_heatmap.pdf", 4.2, 0.13 * ng + 1.5)

le <- strsplit(gs_row("Classical_Mono", TNF)$leadingEdge, ";")[[1]]
dm <- DE[["Classical_Mono"]]; top9 <- head(dm[dm$gene %in% le, ][order(dm$PValue[dm$gene %in% le]), "gene"], 9)
P <- pbcpm("Classical_Mono"); top9 <- intersect(top9, rownames(P$lcpm))
pg <- do.call(rbind, lapply(top9, function(g) data.frame(gene=g, sample=colnames(P$lcpm), lcpm=P$lcpm[g, ])))
pg$subject <- P$sm[pg$sample, "subject"]; pg$cond <- factor(unname(COND_LAB[P$sm[pg$sample, "condition"]]), levels=COND_LAB)
pg$gene <- factor(pg$gene, levels=top9)
pg$lab <- factor(sprintf("%s (log2FC %+.2f, FDR %.1e)", pg$gene, dm$logFC[match(pg$gene, dm$gene)], dm$FDR[match(pg$gene, dm$gene)]),
                 levels=sprintf("%s (log2FC %+.2f, FDR %.1e)", top9, dm$logFC[match(top9, dm$gene)], dm$FDR[match(top9, dm$gene)]))
p5c <- ggplot(pg, aes(cond, lcpm, group=subject)) + geom_line(color="grey60", linewidth=0.3) + geom_point(aes(color=subject), size=1.6) +
  facet_wrap(~lab, scales="free_y", ncol=3) + scale_color_manual(values=SUBJ_COL, name="Subject") +
  labs(title="Classical monocytes: top TNF-alpha/NF-kB leading-edge genes", x=NULL, y="Pseudobulk log2 CPM") + TH +
  theme(strip.text=element_text(face="italic", size=6.5))
sv(p5c, "Fig5c_Mono_TNFA_top_genes_paired.pdf", 6.5, 5.5)

tg <- intersect(H[[TNF]], rownames(obj))
obj <- AddModuleScore(obj, features=list(tg), name="TNFA_score", seed=1234)
ms <- obj@meta.data %>% filter(celltype %in% de_types) %>% group_by(celltype, sample, subject, cond) %>% summarise(score=mean(TNFA_score1), .groups="drop")
ms$ct <- factor(nice[ms$celltype], levels=nice[de_types])
p5d <- ggplot(ms, aes(cond, score, group=subject)) + geom_line(color="grey60", linewidth=0.3) + geom_point(aes(color=subject), size=1.5) +
  facet_wrap(~ct, ncol=5) + scale_color_manual(values=SUBJ_COL, name="Subject") +
  labs(title="Hallmark TNF-alpha/NF-kB module score (mean per sample)", x=NULL, y="Module score") + TH + theme(axis.text.x=element_text(angle=30, hjust=1))
sv(p5d, "Fig5d_TNFA_module_score_by_celltype.pdf", 7.5, 3.8)
mo <- obj@meta.data %>% filter(celltype == "Classical_Mono")
p5e <- ggplot(mo, aes(subject, TNFA_score1, fill=cond)) + geom_violin(scale="width", linewidth=0.2, position=position_dodge(0.8), width=0.75) +
  geom_boxplot(width=0.15, outlier.shape=NA, linewidth=0.2, position=position_dodge(0.8), fill="white") +
  scale_fill_manual(values=COND_COL, name=NULL) + labs(title="Classical monocytes: TNF-alpha/NF-kB score per cell", x=NULL, y="Module score") + TH
sv(p5e, "Fig5e_Mono_TNFA_score_violin.pdf", 4, 3)
pf <- FeaturePlot(obj, features="TNFA_score1", reduction="umap_h", split.by="cond", raster=TRUE, raster.dpi=rd, pt.size=1.2, order=TRUE, keep.scale="all") &
  scale_color_gradientn(colors=c("grey90", "#fdbb84", "#d7301f", "#7f0000")) & TH & labs(x="UMAP 1", y="UMAP 2")
sv(pf + plot_annotation(title="TNF-alpha/NF-kB module score", theme=theme(plot.title=element_text(face="bold", size=9))), "Fig5f_TNFA_score_UMAP_by_condition.pdf", 7, 3.6)

## ================= FIGURE 6: CD4 JAK-STAT, cholesterol, NK interferon =================
cat("Figure 6\n")
sv(le_heat("CD4_memory_T", "HALLMARK_IL6_JAK_STAT3_SIGNALING"), "Fig6a_CD4mem_IL6_JAK_STAT3_heatmap.pdf", 4.2, 3.2)
sv(le_heat("Treg", "HALLMARK_IL2_STAT5_SIGNALING"), "Fig6b_Treg_IL2_STAT5_heatmap.pdf", 4.2, 5.4)
sv(le_heat("CD4_naive_T", "HALLMARK_CHOLESTEROL_HOMEOSTASIS"), "Fig6c_CD4naive_cholesterol_heatmap.pdf", 4.2, 4.3)
sv(le_heat("NK", "HALLMARK_INTERFERON_ALPHA_RESPONSE"), "Fig6d_NK_IFNalpha_heatmap.pdf", 4.2, 5.4)
fg <- c("SOCS1","SOCS3","CISH","BCL3","SBNO2","PIM1","JAK3","ZNRF1","LDLR")
fc <- do.call(rbind, lapply(c("CD4_naive_T","CD4_memory_T","Treg","CD8_TEM","NK","B_cells","Classical_Mono"), function(ct) {
  P <- pbcpm(ct); sm <- P$sm; g <- intersect(fg, rownames(P$lcpm))
  do.call(rbind, lapply(unique(sm$subject), function(s) { a <- sm$sample[sm$subject == s & sm$condition == "A"]; c <- sm$sample[sm$subject == s & sm$condition == "C"]
    data.frame(ct=nice[ct], subject=s, gene=g, lfc=P$lcpm[g, c] - P$lcpm[g, a]) })) }))
fc$ct <- factor(fc$ct, levels=nice[c("CD4_naive_T","CD4_memory_T","Treg","CD8_TEM","NK","B_cells","Classical_Mono")]); fc$gene <- factor(fc$gene, levels=fg)
p6e <- ggplot(fc, aes(gene, lfc)) + geom_hline(yintercept=0, linewidth=0.2) +
  stat_summary(fun=mean, geom="col", fill="grey80", width=0.7) + geom_point(aes(color=subject), size=1, position=position_jitter(width=0.12, seed=1)) +
  facet_wrap(~ct, ncol=4) + scale_color_manual(values=SUBJ_COL, name="Subject") +
  labs(title="STAT target and LDLR induction by testosterone is CD4-T-cell selective", x=NULL, y="log2FC within subject (Testosterone - Baseline)") +
  TH + theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, face="italic"))
sv(p6e, "Fig6e_STAT_LDLR_pairedFC_by_celltype.pdf", 8, 4.5)

## ================= SUPPLEMENT =================
cat("Supplement\n")
q <- rbind(data.frame(sample=meta$sample, metric="Genes per cell", v=meta$nFeature_RNA), data.frame(sample=meta$sample, metric="UMIs per cell", v=meta$nCount_RNA),
           data.frame(sample=meta$sample, metric="% mitochondrial", v=meta$percent.mt))
q$metric <- factor(q$metric, levels=c("Genes per cell", "UMIs per cell", "% mitochondrial"))
pS1 <- ggplot(q, aes(sample, v, fill=sample)) + geom_violin(scale="width", linewidth=0.2) + geom_boxplot(width=0.12, outlier.shape=NA, linewidth=0.2, fill="white") +
  facet_wrap(~metric, scales="free_y", ncol=3) + labs(title="QC after filtering", x=NULL, y=NULL) + TH + theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1))
sv(pS1, "FigS1_QC_violin.pdf", 7.5, 2.8)
pS2 <- (DimPlot(obj, reduction="umap_un", group.by="subject", cols=SUBJ_COL, raster=TRUE, raster.dpi=rd, pt.size=1.2, shuffle=TRUE) + labs(title="Before Harmony", x="UMAP 1", y="UMAP 2") + TH) +
       (DimPlot(obj, reduction="umap_h", group.by="subject", cols=SUBJ_COL, raster=TRUE, raster.dpi=rd, pt.size=1.2, shuffle=TRUE) + labs(title="After Harmony (by subject)", x="UMAP 1", y="UMAP 2") + TH)
sv(pS2, "FigS2_integration_by_subject.pdf", 8, 3.6)
rho <- read.csv("results/05b_soupx/soupx_contamination.csv"); rho$cond <- factor(unname(COND_LAB[rho$condition]), levels=COND_LAB)
pS3 <- ggplot(rho, aes(cond, rho_pct, group=subject)) + geom_line(color="grey60", linewidth=0.3) + geom_point(aes(color=subject), size=2) +
  scale_color_manual(values=SUBJ_COL, name="Subject") + labs(title="Ambient RNA (SoupX)", x=NULL, y="Estimated contamination (%)") + TH
sv(pS3, "FigS3_SoupX_contamination.pdf", 2.8, 2.6)

writeLines(c(
"Fig1a  UMAP of 15 major cell types (Harmony-integrated)", "Fig1b  UMAP split by condition", "Fig1c  Dot plot of canonical markers", "Fig1d  Stacked composition per sample",
"Fig2   Cell-type proportions, paired lines per subject",
"Fig3a  DEG counts per cell type (paired pseudobulk edgeR, SoupX-ambient genes removed, FDR<0.05)", "Fig3b  Volcano plots, all cell types (Fig3_volcano_<celltype>.pdf = single panels)", "Fig3c  Dot plot of key regulated genes, cell type x condition",
"Fig4a  Hallmark GSEA dot plot across cell types", "Fig4b  GSEA enrichment plots for key pathways",
"Fig5a  Monocyte TNF-alpha/NF-kB GSEA enrichment plot", "Fig5b  Monocyte TNF-alpha leading-edge heatmap (pseudobulk, centered within subject)", "Fig5c  Top monocyte TNF-alpha genes, paired",
"Fig5d  TNF-alpha module score per cell type, paired", "Fig5e  Monocyte TNF-alpha score per cell, violin", "Fig5f  TNF-alpha module score on UMAP by condition",
"Fig6a-d Leading-edge heatmaps: CD4 memory IL6/JAK/STAT3, Treg IL2/STAT5, CD4 naive cholesterol, NK IFN-alpha", "Fig6e  Within-subject log2FC of STAT targets and LDLR across cell types",
"FigS1  QC violins after filtering", "FigS2  UMAP by subject before/after Harmony", "FigS3  SoupX ambient contamination per sample"), file.path(out, "figure_list.txt"))
cat("Done. Files in", out, ":\n"); print(list.files(out))
