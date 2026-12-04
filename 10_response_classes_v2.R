## Step 10 (v2, Nov 2026): classify testosterone-responsive genes against the testosterone-treated eugonadal reference (S99_C)
## position = (S99_C - mean hypogonadal untreated) / (mean hypogonadal treated - mean hypogonadal untreated)
## Restored >= 0.75; Restored with overshoot 0.25-0.75; Overshoot 0-0.25; Amplified < 0. eu_response is an annotation only.
cat("Step 10 v2 started:", format(Sys.time()), "\n")
suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(Matrix); library(msigdbr); library(dplyr); library(ggplot2) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/10_classes_v2"; dir.create(out, recursive=TRUE, showWarnings=FALSE); options(width=220)
ref <- readRDS("results/05b_soupx/obj_soupx.rds"); q <- readRDS("results/08_eugonadal/S99_annotated.rds")
shared <- readLines("ref/AR_shared_genes.txt"); cond <- readLines("ref/AR_conditional_genes.txt")
Hd <- msigdbr(species="Homo sapiens", collection="H"); TNFA <- unique(Hd$gene_symbol[Hd$gs_name == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"])
ord <- c("26S01_1","26S01_3","26S02_1","26S02_3","26S05_1","26S05_3","S99_A","S99_C")
U <- c("26S01_1","26S02_1","26S05_1"); Tr <- c("26S01_3","26S02_3","26S05_3")
pb <- function(o, ct) { m <- o@meta.data; cells <- rownames(m)[m$celltype == ct]; g <- factor(as.character(m[cells, "sample"]))
  mm <- sparse.model.matrix(~0 + g); colnames(mm) <- levels(g); as.matrix(LayerData(o, assay="RNA", layer="counts")[, cells] %*% mm) }
cts <- c("Classical_Mono","CD4_naive_T","CD4_memory_T","Treg","NK","CD8_TEM","B_cells")
K <- c("Restored","Restored with overshoot","Overshoot","Amplified")
ALL <- list(); ENR <- list()
for (ct in cts) {
  a <- pb(ref, ct); b <- pb(q, ct); gs <- intersect(rownames(a), rownames(b))
  y <- normLibSizes(DGEList(cbind(a[gs, ], b[gs, ])[, ord]))
  expd <- rowMeans(cpm(y)) >= 1
  l <- cpm(y, log=TRUE, prior.count=2)[expd, ]
  de <- read.csv(file.path("results/05c_DE_final", paste0(ct, "_C_vs_A_final.csv")))
  amb <- { d <- read.csv(file.path("results/05c_DE_final", paste0(ct, "_edgeR_with_ambient_flags.csv"))); d$gene[d$ambient_flag] }
  l <- l[!rownames(l) %in% amb, ]
  dh <- l[, Tr] - l[, U]; delta <- rowMeans(dh)
  consistent <- apply(sign(dh), 1, function(s) all(s == s[1]) && s[1] != 0)
  resp <- rownames(l) %in% de$gene[de$FDR < 0.10] & consistent & abs(delta) >= 0.3
  eu_ratio <- (l[, "S99_C"] - l[, "S99_A"]) / delta
  pos <- (l[, "S99_C"] - rowMeans(l[, U])) / delta
  cls <- ifelse(!resp, "Not responsive", ifelse(pos >= 0.75, "Restored", ifelse(pos >= 0.25, "Restored with overshoot", ifelse(pos >= 0, "Overshoot", "Amplified"))))
  eu_resp <- ifelse(!resp, "", ifelse(eu_ratio >= 0.5, "same", ifelse(eu_ratio <= -0.5, "opposite", "none")))
  D <- data.frame(celltype=ct, gene=rownames(l), round(l, 2), hypo_delta=round(delta, 2), eu_delta=round(l[, "S99_C"] - l[, "S99_A"], 2),
                  eu_ratio=round(eu_ratio, 2), position_vs_EuT=round(pos, 2), class=cls, eu_response=eu_resp,
                  AR=ifelse(rownames(l) %in% cond, "Conditional", ifelse(rownames(l) %in% shared, "Shared", "None")),
                  in_TNFA=rownames(l) %in% TNFA, check.names=FALSE)
  ALL[[ct]] <- D
  for (k in K) for (ar in c("Shared","Conditional")) {
    inK <- D$class == k; hit <- D$AR == ar
    if (sum(inK) < 3) next
    ft <- fisher.test(table(factor(inK, c(TRUE, FALSE)), factor(hit, c(TRUE, FALSE))))
    ENR[[paste(ct, k, ar)]] <- data.frame(celltype=ct, class=k, AR_peak=ar, n_class=sum(inK), n_with_peak=sum(inK & hit),
      pct_class=round(100 * mean(hit[inK]), 1), pct_background=round(100 * mean(hit), 1), OR=round(unname(ft$estimate), 2), P=signif(ft$p.value, 2)) }
  cat("  done:", ct, sum(resp), "responsive genes\n")
}
A <- do.call(rbind, ALL); write.csv(A, file.path(out, "gene_classes_all_celltypes.csv"), row.names=FALSE)
E <- do.call(rbind, ENR); E$FDR <- signif(p.adjust(E$P, "BH"), 2); write.csv(E, file.path(out, "AR_enrichment_by_class.csv"), row.names=FALSE)
CMH <- list()
for (k in K) for (ar in c("Shared","Conditional")) {
  tabs <- sapply(c("CD4_naive_T","CD4_memory_T","Treg"), function(ct) { D <- A[A$celltype == ct, ]; inK <- D$class == k; hit <- D$AR == ar
    c(sum(inK & hit), sum(!inK & hit), sum(inK & !hit), sum(!inK & !hit)) })
  mt <- mantelhaen.test(array(tabs, dim=c(2, 2, 3)), correct=FALSE)
  CMH[[paste(k, ar)]] <- data.frame(class=k, AR_peak=ar, n_class=sum(tabs[c(1,3), ]), pct_class=round(100*sum(tabs[1, ])/sum(tabs[c(1,3), ]), 1),
    pct_background=round(100*sum(tabs[c(1,2), ])/sum(tabs), 1), OR_MH=round(unname(mt$estimate), 2), P=signif(mt$p.value, 2)) }
CM <- do.call(rbind, CMH); write.csv(CM, file.path(out, "AR_enrichment_CMH_CD4.csv"), row.names=FALSE); print(CM, row.names=FALSE)
cat("\nAll CSV files written to", out, "\n")
R <- A[A$class != "Not responsive", ]
cat("\n== Class counts per cell type ==\n"); print(as.data.frame.matrix(table(R$celltype, R$class)))
cat("\n== AR peak enrichment by class ==\n"); print(E[order(E$P), ], row.names=FALSE)
cat("\nDone:", format(Sys.time()), "\n")
