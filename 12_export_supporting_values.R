## Step 12: export the plotted values that are not yet in CSV form, for the JCI Supporting Data Values file.
## Mirrors the computations in 07_pub_figures.R (same objects, same pseudobulk, same module score seed).
suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(Matrix); library(msigdbr); library(data.table); library(dplyr) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/12_supporting_values"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(1234)
COND_LAB <- c(A = "Baseline", C = "Testosterone")
de_types <- c("CD4_naive_T","CD4_memory_T","Treg","MAIT","CD8_TEM","NK","NK_CD56bright","B_cells","Classical_Mono","Basophils")
wr <- function(d, f) { fwrite(d, file.path(out, f)); cat("  wrote", f, nrow(d), "rows\n") }

obj <- readRDS("results/05b_soupx/obj_soupx.rds"); DefaultAssay(obj) <- "RNA"
major <- c("4"="CD4 naive T","13"="CD4 naive T","1"="CD4 memory T","11"="CD4 memory T","8"="Treg","7"="MAIT","2"="CD8 effector memory T","10"="Other T",
           "0"="NK CD56dim","12"="NK CD56dim","15"="NK CD56dim","9"="NK CD56bright","6"="B cells","19"="Plasmablasts",
           "3"="Monocytes","14"="Monocytes","5"="Basophils","16"="Neutrophils","18"="pDC","17"="Platelets")
obj$major <- unname(major[as.character(obj$h_clusters)])
meta <- obj@meta.data
smeta <- unique(meta[, c("sample","subject","condition")]); smeta$sample <- as.character(smeta$sample); rownames(smeta) <- smeta$sample
counts <- LayerData(obj, assay = "RNA", layer = "counts")

## Fig 1D / Supp Fig 1D: composition per sample (major populations)
comp <- meta %>% count(sample, subject, condition, major, name = "n_cells") %>% group_by(sample) %>% mutate(pct_of_sample = round(100 * n_cells / sum(n_cells), 3)) %>% ungroup()
wr(comp, "Fig1D_SuppFig1D_composition_per_sample.csv")
## Fig 1A: cells per population
wr(meta %>% count(major, name = "n_cells"), "Fig1A_cells_per_population.csv")

## Supp Fig 1A: QC per sample (summary statistics of the plotted distributions)
qc <- meta %>% group_by(sample) %>% summarise(n_cells = n(),
  genes_median = median(nFeature_RNA), genes_q1 = quantile(nFeature_RNA, 0.25), genes_q3 = quantile(nFeature_RNA, 0.75),
  umis_median = median(nCount_RNA), umis_q1 = quantile(nCount_RNA, 0.25), umis_q3 = quantile(nCount_RNA, 0.75),
  pct_mt_median = median(percent.mt), pct_mt_q1 = quantile(percent.mt, 0.25), pct_mt_q3 = quantile(percent.mt, 0.75))
wr(qc, "SuppFig1A_QC_per_sample.csv")
## Supp Fig 1C: SoupX contamination
wr(fread("results/05b_soupx/soupx_contamination.csv"), "SuppFig1C_SoupX_contamination.csv")

## pseudobulk log2CPM exactly as in 07_pub_figures.R
DE <- lapply(setNames(de_types, de_types), function(ct) read.csv(file.path("results/05c_DE_final", paste0(ct, "_C_vs_A_final.csv"))))
A <- fread("results/06_GSEA/ALL_fgsea_results.csv")
pbcpm <- function(ct) {
  cells <- rownames(meta)[meta$celltype == ct]
  grp <- factor(as.character(meta[cells, "sample"])); mm <- sparse.model.matrix(~0 + grp); colnames(mm) <- levels(grp)
  pb <- as.matrix(counts[, cells] %*% mm); sm <- smeta[colnames(pb), ]
  y <- DGEList(pb); y <- normLibSizes(y[filterByExpr(y, group = sm$condition), , keep.lib.sizes = FALSE])
  list(lcpm = cpm(y, log = TRUE, prior.count = 1), sm = sm)
}
le_values <- function(ct, pw, n = 30) {
  le <- strsplit(A[celltype == ct & pathway == pw]$leadingEdge, ";")[[1]]
  d <- DE[[ct]]; d <- head(d[d$gene %in% le, ][order(d$PValue[d$gene %in% le]), ], n)
  P <- pbcpm(ct); g <- intersect(d$gene, rownames(P$lcpm)); M <- P$lcpm[g, , drop = FALSE]; sm <- P$sm
  C <- M; for (s in unique(sm$subject)) { cc <- rownames(sm)[sm$subject == s]; C[, cc] <- M[, cc] - rowMeans(M[, cc, drop = FALSE]) }
  data.frame(celltype = ct, pathway = pw, gene = rep(g, ncol(M)), sample = rep(colnames(M), each = length(g)),
             subject = rep(sm[colnames(M), "subject"], each = length(g)), condition = rep(unname(COND_LAB[sm[colnames(M), "condition"]]), each = length(g)),
             log2CPM = round(as.vector(M), 4), log2CPM_centered_within_subject = round(as.vector(C), 4),
             log2FC_edgeR = round(d$logFC[match(rep(g, ncol(M)), d$gene)], 4), FDR = signif(d$FDR[match(rep(g, ncol(M)), d$gene)], 4))
}
TNF <- "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
wr(le_values("Classical_Mono", TNF), "Fig2C_Mono_TNFA_leadingedge_heatmap.csv")
wr(le_values("CD4_naive_T", "HALLMARK_CHOLESTEROL_HOMEOSTASIS"), "Fig2G_CD4naive_cholesterol_heatmap.csv")
wr(le_values("CD4_memory_T", "HALLMARK_IL6_JAK_STAT3_SIGNALING"), "SuppFig3E_CD4mem_IL6_JAK_STAT3_heatmap.csv")
wr(le_values("Treg", "HALLMARK_IL2_STAT5_SIGNALING"), "SuppFig3F_Treg_IL2_STAT5_heatmap.csv")
wr(le_values("NK", "HALLMARK_INTERFERON_ALPHA_RESPONSE"), "SuppFig3G_NK_IFNalpha_heatmap.csv")
## Supp Fig 3D: top 9 monocyte TNF leading-edge genes, paired pseudobulk
le <- strsplit(A[celltype == "Classical_Mono" & pathway == TNF]$leadingEdge, ";")[[1]]
dm <- DE[["Classical_Mono"]]; top9 <- head(dm[dm$gene %in% le, ][order(dm$PValue[dm$gene %in% le]), "gene"], 9)
P <- pbcpm("Classical_Mono"); top9 <- intersect(top9, rownames(P$lcpm))
wr(do.call(rbind, lapply(top9, function(g) data.frame(gene = g, sample = colnames(P$lcpm), subject = P$sm[colnames(P$lcpm), "subject"],
   condition = unname(COND_LAB[P$sm[colnames(P$lcpm), "condition"]]), log2CPM = round(P$lcpm[g, ], 4)))), "SuppFig3D_Mono_TNFA_top_genes_paired.csv")
## Fig 2F: STAT targets and LDLR, within-subject log2FC
fg <- c("SOCS1","SOCS3","CISH","BCL3","SBNO2","PIM1","JAK3","ZNRF1","LDLR")
wr(do.call(rbind, lapply(c("CD4_naive_T","CD4_memory_T","Treg","CD8_TEM","NK","B_cells","Classical_Mono"), function(ct) {
  P <- pbcpm(ct); sm <- P$sm; g <- intersect(fg, rownames(P$lcpm))
  do.call(rbind, lapply(unique(sm$subject), function(s) { a <- sm$sample[sm$subject == s & sm$condition == "A"]; c <- sm$sample[sm$subject == s & sm$condition == "C"]
    data.frame(celltype = ct, subject = s, gene = g, log2FC = round(P$lcpm[g, c] - P$lcpm[g, a], 4)) })) })), "Fig2F_STAT_LDLR_log2FC_by_subject.csv")

## Fig 2D and Supp Fig 3B/C: TNF-alpha module score (same call and seed as 07_pub_figures.R)
Hd <- msigdbr(species = "Homo sapiens", collection = "H"); tg <- intersect(unique(Hd$gene_symbol[Hd$gs_name == TNF]), rownames(obj))
obj <- AddModuleScore(obj, features = list(tg), name = "TNFA_score", seed = 1234)
m2 <- obj@meta.data
wr(m2 %>% filter(celltype %in% de_types) %>% group_by(celltype, sample, subject, condition) %>% summarise(n_cells = n(), mean_score = round(mean(TNFA_score1), 5), .groups = "drop"),
   "Fig2D_TNFA_module_score_mean_per_sample.csv")
wr(m2 %>% filter(celltype == "Classical_Mono") %>% group_by(sample, subject, condition) %>%
   summarise(n_cells = n(), median = median(TNFA_score1), q1 = quantile(TNFA_score1, 0.25), q3 = quantile(TNFA_score1, 0.75), .groups = "drop"),
   "SuppFig3B_Mono_TNFA_score_per_cell_summary.csv")

## Supp Fig 4A: eugonadal cells per cell type (reference-mapped)
q <- readRDS("results/08_eugonadal/S99_annotated.rds")
wr(q@meta.data %>% count(sample, celltype, name = "n_cells"), "SuppFig4_S99_cells_per_celltype.csv")
fine <- rbind(meta[, c("sample","celltype_fine")], q@meta.data[, c("sample","celltype_fine")])
wr(fine %>% count(sample, celltype_fine, name = "n_cells") %>% group_by(sample) %>% mutate(pct_of_sample = round(100 * n_cells / sum(n_cells), 4)) %>% ungroup(),
   "SuppFig4A_fine_composition_per_sample.csv")
cat("\nDone. Outputs in", out, "\n")
