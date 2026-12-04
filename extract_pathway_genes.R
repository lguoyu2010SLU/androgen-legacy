#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

kegg <- read.csv("/home/gling/CR01_vs_Monocyte_AR/03_go_kegg/Monocyte_KEGG.csv")

get_pathway_genes <- function(kegg_df, pattern) {
  row <- kegg_df[grepl(pattern, kegg_df$Description, ignore.case = TRUE), ]
  if (nrow(row) == 0) {
    cat("No pathway found matching:", pattern, "\n")
    return(NULL)
  }
  for (i in seq_len(nrow(row))) {
    entrez_ids <- strsplit(row$geneID[i], "/")[[1]]
    symbols <- mapIds(org.Hs.eg.db, keys = entrez_ids, column = "SYMBOL",
                       keytype = "ENTREZID", multiVals = "first")
    gene_names <- mapIds(org.Hs.eg.db, keys = entrez_ids, column = "GENENAME",
                          keytype = "ENTREZID", multiVals = "first")

    cat("\n=== Pathway:", row$Description[i], "===\n")
    cat("Gene count:", row$Count[i], " | FoldEnrichment:", row$FoldEnrichment[i],
        " | p.adjust:", row$p.adjust[i], "\n\n")

    df <- data.frame(Entrez = entrez_ids, Symbol = symbols, Name = gene_names,
                      row.names = NULL)
    df <- df[order(df$Symbol), ]
    print(df, row.names = FALSE)

    cat("\nSymbol list (comma-separated):\n")
    cat(paste(sort(symbols), collapse = ", "), "\n")
  }
}

cat("############################################\n")
cat("LIPID AND ATHEROSCLEROSIS\n")
cat("############################################\n")
get_pathway_genes(kegg, "atherosclerosis")

cat("\n\n############################################\n")
cat("LYSOSOME\n")
cat("############################################\n")
get_pathway_genes(kegg, "lysosome")