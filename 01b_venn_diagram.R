#!/usr/bin/env Rscript
# Generates a Venn diagram for PBMC vs Monocyte AR peak overlap using VennDiagram
# (pure R, no compiled/Rust dependency — unlike eulerr).

if (!requireNamespace("VennDiagram", quietly = TRUE)) {
  install.packages("VennDiagram", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(library(VennDiagram))

workdir <- "/home/gling/CR01_vs_Monocyte_AR/01_overlap"
setwd(workdir)

count_lines <- function(f) as.integer(system(paste("wc -l <", f), intern = TRUE))

n_pbmc  <- count_lines("PBMC.sorted.bed")
n_mono  <- count_lines("Monocyte.sorted.bed")
n_pbmc_only  <- count_lines("PBMC_specific.bed")
n_mono_only  <- count_lines("Monocyte_specific.bed")
n_shared_pbmc <- count_lines("PBMC_peaks_overlapping_Monocyte.bed")

n_shared <- n_shared_pbmc

futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

venn.plot <- draw.pairwise.venn(
  area1 = n_pbmc,
  area2 = n_mono,
  cross.area = n_shared,
  category = c("PBMC", "Monocyte"),
  fill = c("#3B7DD8", "#D85A3B"),
  alpha = c(0.6, 0.6),
  cat.pos = c(-20, 20),
  cat.dist = c(0.05, 0.05),
  cex = 1.5,
  cat.cex = 1.3,
  fontface = "bold",
  main = "AR Consensus Peak Overlap: PBMC vs Monocyte"
)

pdf("AR_peak_overlap_venn.pdf", width = 6, height = 6)
grid::grid.newpage()
grid::grid.draw(venn.plot)
dev.off()

cat("Saved: ", file.path(workdir, "AR_peak_overlap_venn.pdf"), "\n")
cat("PBMC total:", n_pbmc, " | Monocyte total:", n_mono, "\n")
cat("PBMC-only:", n_pbmc_only, " | Monocyte-only:", n_mono_only, " | Shared (PBMC-side count):", n_shared, "\n")