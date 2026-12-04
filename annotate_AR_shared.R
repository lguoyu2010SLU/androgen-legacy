# Shared AR CUT&RUN peak annotation
# Human genome: hg38

input <- "/home/gling/histone/motif_analysis/peak_sets/AR_shared_peaks.bed"
outdir <- "/home/gling/histone/motif_analysis/AR_shared_annotation"

dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

packages <- c(
  "ChIPseeker",
  "GenomicRanges",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "org.Hs.eg.db"
)

for (p in packages) {
  if (!requireNamespace(p, quietly=TRUE)) {
    stop("Missing required package: ", p)
  }
}

library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

# Annotate peaks with nearest genes and genomic features
peakAnno <- annotatePeak(
  input,
  TxDb=txdb,
  tssRegion=c(-3000,3000),
  annoDb="org.Hs.eg.db",
  verbose=TRUE
)

df <- as.data.frame(peakAnno)

# Save complete peak-to-gene annotation
write.csv(
  df,
  file.path(outdir, "AR_shared_peak_gene_annotation.csv"),
  row.names=FALSE
)

# Unique nearest genes
genes <- sort(unique(na.omit(df$SYMBOL)))
genes <- genes[genes != ""]

write.csv(
  data.frame(Gene=genes),
  file.path(outdir, "AR_shared_unique_genes.csv"),
  row.names=FALSE
)

# Promoter-associated genes
promoter <- df[grepl("^Promoter", df$annotation), ]

write.csv(
  promoter,
  file.path(outdir, "AR_shared_promoter_peaks.csv"),
  row.names=FALSE
)

# Genomic annotation distribution
pdf(file.path(outdir, "AR_shared_annotation_distribution.pdf"))
plotAnnoPie(peakAnno)
dev.off()

cat("\n=== AR SHARED PEAK SUMMARY ===\n")
cat("Total peaks:", nrow(df), "\n")
cat("Unique nearest genes:", length(genes), "\n")
cat("Promoter-associated peaks:", nrow(promoter), "\n")
cat("Output directory:", outdir, "\n")