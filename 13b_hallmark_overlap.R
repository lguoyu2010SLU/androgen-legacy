## Step 13b: Figure 4B, fraction of genes in each Hallmark set with an AR peak (nearest-gene assignment, fresh eugonadal PBMCs).
## Run after 13a with the scRNA environment:  Rscript scripts/13b_hallmark_overlap.R
suppressPackageStartupMessages({ library(msigdbr) })
out <- "/home/gling/scRNA_h_Claude/results/13_cutrun"
A <- read.csv(file.path(out, "Fig4A_fresh_PBMC_AR_peaks_annotated.csv"))
bound <- unique(na.omit(A$SYMBOL))
H <- msigdbr(species = "Homo sapiens", collection = "H"); S <- split(H$gene_symbol, H$gs_name)
R <- do.call(rbind, lapply(names(S), function(n) { g <- unique(S[[n]]); data.frame(pathway = sub("HALLMARK_", "", n), n_genes = length(g),
  n_with_AR_peak = sum(g %in% bound), pct = round(100 * mean(g %in% bound), 1)) }))
R <- R[order(-R$pct), ]
write.csv(R, file.path(out, "Fig4B_Hallmark_AR_overlap.csv"), row.names = FALSE)
cat("AR-bound genes:", length(bound), "\n"); print(head(R[R$pathway %in% c("INFLAMMATORY_RESPONSE","TNFA_SIGNALING_VIA_NFKB","INTERFERON_GAMMA_RESPONSE","INTERFERON_ALPHA_RESPONSE"), ], 10), row.names = FALSE)
cat("\nDone 13b.\n")
