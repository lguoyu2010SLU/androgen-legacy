## Step 13a (CUT&RUN): peak annotation and enrichment for Figures 4 and 5E-F.
## Run in the ChIPseeker environment on the LOGIN node (KEGG enrichment needs internet access):
##   /home/gling/work/conda/env-r-chipseeker/bin/Rscript scripts/13a_cutrun_annotation.R
suppressPackageStartupMessages({ library(ChIPseeker); library(TxDb.Hsapiens.UCSC.hg38.knownGene); library(org.Hs.eg.db)
  library(clusterProfiler); library(GenomicRanges) })
out <- "/home/gling/scRNA_h_Claude/results/13_cutrun"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
std <- paste0("chr", c(1:22, "X", "Y"))
rd <- function(f) { p <- readPeakFile(f); p[as.character(seqnames(p)) %in% std] }
wr <- function(d, f) { write.csv(d, file.path(out, f), row.names = FALSE); cat("  wrote", f, nrow(d), "rows\n") }

## ---- Figure 4A: genomic distribution of AR peaks in freshly isolated eugonadal PBMCs (CR01, MACS2 reproducible consensus)
fresh <- "/home/gling/CR01/OUTDIR_CR01_AR/03_peak_calling/05_consensus_peaks_macs2/AR.macs2.consensus.reproducible.bed"
pk <- rd(fresh); cat("Fresh PBMC AR consensus peaks (standard chromosomes):", length(pk), "of", length(readPeakFile(fresh)), "\n")
an <- annotatePeak(pk, tssRegion = c(-3000, 3000), TxDb = txdb, annoDb = "org.Hs.eg.db", verbose = FALSE)
A <- as.data.frame(an); wr(A, "Fig4A_fresh_PBMC_AR_peaks_annotated.csv")
wr(an@annoStat, "Fig4A_fresh_PBMC_AR_annotation_stats.csv")
## collapsed categories used in the text
cat5 <- with(A, ifelse(grepl("Promoter", annotation), "Promoter", ifelse(grepl("Exon|UTR", annotation), "Exon/UTR",
             ifelse(grepl("Intron", annotation), "Intron", ifelse(grepl("Downstream", annotation), "Downstream", "Distal intergenic")))))
wr(as.data.frame(table(category = cat5)), "Fig4A_fresh_PBMC_AR_collapsed_categories.csv")

## ---- Figure 5E-F: enrichment of genes near AR consensus peaks in freshly isolated eugonadal monocytes
mono_f <- Sys.glob("/home/gling/histone/monocyte/*AR*consensus*.bed")
mono_f <- if (length(mono_f)) mono_f[1] else "/home/gling/scRNA_h_Claude/ref/monocyte_AR_consensus_from_SuppTable7.bed"
cat("Monocyte AR peak file:", mono_f, "\n")
mp <- rd(mono_f); man <- as.data.frame(annotatePeak(mp, tssRegion = c(-3000, 3000), TxDb = txdb, annoDb = "org.Hs.eg.db", verbose = FALSE))
wr(man, "Fig5EF_monocyte_AR_peaks_annotated.csv")
eg <- unique(na.omit(man$geneId)); cat("Monocyte AR genes:", length(eg), "\n")
bp <- enrichGO(eg, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
wr(as.data.frame(bp), "monocyte_GO_BP.csv")
kg <- tryCatch(setReadable(enrichKEGG(eg, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 0.05), org.Hs.eg.db, "ENTREZID"),
               error = function(e) { cat("KEGG failed (no internet on this node?):", conditionMessage(e), "\n"); NULL })
if (!is.null(kg)) wr(as.data.frame(kg), "monocyte_KEGG.csv")

## ---- gene coordinates for signal-track panels (Figure 4D-E, bivalent loci)
trk <- c("TLR1","NFKB1","OSM","IL1B","IL1A","CCL2","IRF4","KLF4","LAMP3","NR4A2")
ids <- mapIds(org.Hs.eg.db, trk, "ENTREZID", "SYMBOL")
g <- genes(txdb, single.strand.genes.only = TRUE); g <- g[intersect(na.omit(ids), names(g))]
G <- data.frame(gene = names(ids)[match(names(g), ids)], chrom = as.character(seqnames(g)), start = start(g), end = end(g), strand = as.character(strand(g)))
wr(G, "track_gene_coordinates.csv")
cat("\nDone 13a.\n")
