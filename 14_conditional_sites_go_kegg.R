#!/usr/bin/env Rscript
# ChIPseeker annotation + GO + KEGG enrichment
# Input: AR_Eugona_reproducible_MACS2confirmed.bed (958 peaks, gonadal-specific AR
#        binding sites, confirmed by independent MACS2 re-calling)
# Output: peak annotation table, GO (BP/MF/CC) and KEGG enrichment tables + plots
suppressMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(AnnotationDbi)
})
# ---- Paths ----
input_bed   <- "/home/gling/histone/motif_analysis/Eugo_Reprod_MACS2confirm/AR_Eugona_reproducible_MACS2confirmed.bed"
outdir      <- "/home/gling/histone/motif_analysis/Eugo_Reprod_MACS2confirm/chipseeker_go_kegg"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
# ---- 1. Load peaks and annotate with ChIPseeker ----
peak <- readPeakFile(input_bed)
peakAnno <- annotatePeak(
  peak,
  tssRegion   = c(-3000, 3000),
  TxDb        = txdb,
  annoDb      = "org.Hs.eg.db",
  level       = "gene"
)
# Save the full annotation table
anno_df <- as.data.frame(peakAnno)
write.csv(anno_df, file.path(outdir, "AR_Eugona_MACS2confirmed_ChIPseeker_annotation.csv"), row.names = FALSE)
# Save annotation summary plots
pdf(file.path(outdir, "ChIPseeker_annotation_pie.pdf"), width = 8, height = 6)
plotAnnoPie(peakAnno)
dev.off()
pdf(file.path(outdir, "ChIPseeker_annotation_bar.pdf"), width = 8, height = 5)
plotAnnoBar(peakAnno)
dev.off()
pdf(file.path(outdir, "ChIPseeker_TSS_distance.pdf"), width = 8, height = 5)
plotDistToTSS(peakAnno)
dev.off()
cat("ChIPseeker annotation complete.\n")
cat("Annotation category breakdown:\n")
print(table(anno_df$annotation))
# ---- 2. Prepare gene list for enrichment ----
gene_ids <- unique(na.omit(anno_df$geneId))
cat("\nUnique genes associated with peaks:", length(gene_ids), "\n")
write.csv(
  data.frame(entrez_id = gene_ids),
  file.path(outdir, "AR_Eugona_MACS2confirmed_gene_list.csv"),
  row.names = FALSE
)
# ---- 3. GO enrichment (Biological Process, Molecular Function, Cellular Component) ----
run_go <- function(ont) {
  ego <- enrichGO(
    gene          = gene_ids,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  ego
}
for (ont in c("BP", "MF", "CC")) {
  cat("\nRunning GO enrichment:", ont, "\n")
  ego <- run_go(ont)
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    write.csv(as.data.frame(ego), file.path(outdir, paste0("GO_", ont, "_enrichment.csv")), row.names = FALSE)
    pdf(file.path(outdir, paste0("GO_", ont, "_dotplot.pdf")), width = 9, height = 7)
    print(dotplot(ego, showCategory = 20, title = paste("GO", ont, "enrichment")))
    dev.off()
  } else {
    cat("No significant GO", ont, "terms found at current cutoffs.\n")
  }
}
# ---- 4. KEGG enrichment ----
cat("\nRunning KEGG enrichment...\n")
ekegg <- enrichKEGG(
  gene          = gene_ids,
  organism      = "hsa",
  keyType       = "kegg",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)
if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  ekegg_readable <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(as.data.frame(ekegg_readable), file.path(outdir, "KEGG_enrichment.csv"), row.names = FALSE)
  pdf(file.path(outdir, "KEGG_dotplot.pdf"), width = 9, height = 7)
  print(dotplot(ekegg, showCategory = 20, title = "KEGG pathway enrichment"))
  dev.off()
} else {
  cat("No significant KEGG pathways found at current cutoffs.\n")
}
cat("\n========================================\n")
cat("All analyses complete. Output written to:\n", outdir, "\n")
cat("========================================\n")
