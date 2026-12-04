#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(ggplot2)
})

workdir <- "/home/gling/CR01_vs_Monocyte_AR"
setwd(workdir)
outdir <- "03_go_kegg"
dir.create(outdir, showWarnings = FALSE)

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

peak_files <- list(
  PBMC = "PBMC_AR_consensus.bed",
  Monocyte = "Monocyte_AR_consensus.bed"
)

peaks <- lapply(peak_files, readPeakFile)

peakAnnoList <- lapply(peaks, annotatePeak,
                       TxDb = txdb,
                       tssRegion = c(-3000, 3000),
                       level = "gene",
                       annoDb = "org.Hs.eg.db")

pdf(file.path(outdir, "annotation_feature_distribution.pdf"), width = 8, height = 5)
print(plotAnnoBar(peakAnnoList))
dev.off()

pdf(file.path(outdir, "tss_distance_distribution.pdf"), width = 8, height = 5)
print(plotDistToTSS(peakAnnoList))
dev.off()

gene_lists <- lapply(peakAnnoList, function(x) {
  df <- as.data.frame(x)
  unique(na.omit(df$geneId))
})

for (cond in names(peakAnnoList)) {
  write.csv(as.data.frame(peakAnnoList[[cond]]),
            file.path(outdir, paste0(cond, "_annotated_peaks.csv")),
            row.names = FALSE)
}

go_results <- lapply(names(gene_lists), function(cond) {
  ego <- enrichGO(gene = gene_lists[[cond]],
                   OrgDb = org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)
  write.csv(as.data.frame(ego),
            file.path(outdir, paste0(cond, "_GO_BP.csv")),
            row.names = FALSE)
  ego
})
names(go_results) <- names(gene_lists)

kegg_results <- lapply(names(gene_lists), function(cond) {
  ekegg <- enrichKEGG(gene = gene_lists[[cond]],
                       organism = "hsa",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.2)
  write.csv(as.data.frame(ekegg),
            file.path(outdir, paste0(cond, "_KEGG.csv")),
            row.names = FALSE)
  ekegg
})
names(kegg_results) <- names(gene_lists)

for (cond in names(go_results)) {
  if (!is.null(go_results[[cond]]) && nrow(as.data.frame(go_results[[cond]])) > 0) {
    pdf(file.path(outdir, paste0(cond, "_GO_BP_dotplot.pdf")), width = 8, height = 6)
    print(dotplot(go_results[[cond]], showCategory = 15) + ggtitle(paste(cond, "GO Biological Process")))
    dev.off()
  }
  if (!is.null(kegg_results[[cond]]) && nrow(as.data.frame(kegg_results[[cond]])) > 0) {
    pdf(file.path(outdir, paste0(cond, "_KEGG_dotplot.pdf")), width = 8, height = 6)
    print(dotplot(kegg_results[[cond]], showCategory = 15) + ggtitle(paste(cond, "KEGG Pathways")))
    dev.off()
  }
}

gene_list_for_compare <- gene_lists
cc_go <- compareCluster(geneCluster = gene_list_for_compare,
                         fun = "enrichGO",
                         OrgDb = org.Hs.eg.db,
                         ont = "BP",
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.05,
                         qvalueCutoff = 0.2)

write.csv(as.data.frame(cc_go), file.path(outdir, "PBMC_vs_Monocyte_GO_BP_compareCluster.csv"), row.names = FALSE)

pdf(file.path(outdir, "PBMC_vs_Monocyte_GO_BP_comparison_dotplot.pdf"), width = 9, height = 8)
print(dotplot(cc_go, showCategory = 10) + ggtitle("GO Biological Process: PBMC vs Monocyte AR Peaks"))
dev.off()

cc_kegg <- compareCluster(geneCluster = gene_list_for_compare,
                           fun = "enrichKEGG",
                           organism = "hsa",
                           pvalueCutoff = 0.05,
                           qvalueCutoff = 0.2)

write.csv(as.data.frame(cc_kegg), file.path(outdir, "PBMC_vs_Monocyte_KEGG_compareCluster.csv"), row.names = FALSE)

pdf(file.path(outdir, "PBMC_vs_Monocyte_KEGG_comparison_dotplot.pdf"), width = 9, height = 8)
print(dotplot(cc_kegg, showCategory = 10) + ggtitle("KEGG Pathways: PBMC vs Monocyte AR Peaks"))
dev.off()

cat("GO/KEGG analysis complete. Outputs in:", outdir, "\n")