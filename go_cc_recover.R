#!/usr/bin/env Rscript
# Recover exact GO Cellular Component statistics for the 922-gene stringent set.
# The 16 Jul run reported "No significant GO CC terms"; this re-runs with the
# p-value filters removed so the real numbers can be reported rather than omitted.
# All other parameters match chipseeker_go_kegg_analysis.R exactly.
suppressMessages({
  library(org.Hs.eg.db)
  library(clusterProfiler)
})
base    <- "/home/gling/histone/motif_analysis/Eugo_Reprod_MACS2confirm"
genecsv <- file.path(base, "chipseeker_go_kegg", "AR_Eugona_MACS2confirmed_gene_list.csv")
outdir  <- file.path(base, "GO_CC_recover")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(genecsv))
gene_ids <- unique(na.omit(as.character(read.csv(genecsv)$entrez_id)))
cat("Genes loaded:", length(gene_ids), " (expect 922)\n\n")
# Identical to the original call except pvalueCutoff / qvalueCutoff = 1.
ego <- enrichGO(
  gene          = gene_ids,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,
  qvalueCutoff  = 1,
  readable      = TRUE
)
res <- as.data.frame(ego)
cat("GO CC terms tested:", nrow(res), "\n")
if (nrow(res) == 0) {
  cat("\nNo CC terms returned at all. Check minGSSize (default 10) --\n")
  cat("terms smaller than that are dropped before testing.\n")
  quit(status = 0)
}
num <- function(x, i) as.numeric(sapply(strsplit(x, "/"), `[`, i))
if (!"FoldEnrichment" %in% names(res)) {
  res$FoldEnrichment <- (num(res$GeneRatio, 1) / num(res$GeneRatio, 2)) /
                        (num(res$BgRatio,   1) / num(res$BgRatio,   2))
}
write.csv(res, file.path(outdir, "GO_CC_ALL_TERMS_unfiltered.csv"), row.names = FALSE)
cat("CC universe (denominator):", num(res$GeneRatio, 1:1)[1], "/",
    num(res$GeneRatio, 2)[1], "\n")
cat("  -> on record for this gene set: BP 540, MF 552, KEGG 276\n")
cat("  -> v3 report cites 10/384 for Polycomb; compare the denominator above\n\n")
cat(strrep("=", 70), "\n", sep = "")
cat("POLYCOMB / PRC TERMS\n")
cat(strrep("=", 70), "\n", sep = "")
pc <- res[grepl("polycomb|PRC|PcG|ESC/E\\(Z\\)|chromatin silencing",
                res$Description, ignore.case = TRUE), ]
if (nrow(pc) == 0) {
  cat("No Polycomb-related CC term was tested.\n")
} else {
  print(pc[, c("ID", "Description", "GeneRatio", "BgRatio",
               "FoldEnrichment", "pvalue", "p.adjust")], row.names = FALSE)
  for (i in seq_len(nrow(pc))) {
    cat("\n", pc$ID[i], " genes:\n", sep = "")
    cat(strwrap(pc$geneID[i], width = 68, prefix = "  "), sep = "\n")
  }
}
cat("\n", strrep("=", 70), "\n", sep = "")
cat("TOP 15 CC TERMS BY RAW P-VALUE (none passed p.adj < 0.05 on 16 Jul)\n")
cat(strrep("=", 70), "\n", sep = "")
top <- res[order(res$pvalue), ][1:min(15, nrow(res)), ]
print(top[, c("ID", "Description", "GeneRatio", "FoldEnrichment",
              "pvalue", "p.adjust")], row.names = FALSE)
cat("\nclusterProfiler:", as.character(packageVersion("clusterProfiler")), "\n")
cat("Written to:", outdir, "\n")
