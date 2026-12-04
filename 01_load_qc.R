suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2); library(patchwork) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/01_qc"; dir.create(out, recursive=TRUE, showWarnings=FALSE)
ss <- read.csv("sample_sheet.csv", stringsAsFactors=FALSE)

objs <- lapply(seq_len(nrow(ss)), function(i) {
  f <- file.path("data", ss$file[i])
  if (!file.exists(f)) f <- paste0(f, ".h5")
  if (!file.exists(f)) stop("Missing h5 for ", ss$sample[i], ": ", f)
  m <- Read10X_h5(f)
  if (is.list(m)) m <- m[["Gene Expression"]]
  o <- CreateSeuratObject(m, project=ss$sample[i], min.cells=0, min.features=200)
  o$sample <- ss$sample[i]; o$subject <- ss$subject[i]; o$condition <- ss$condition[i]
  RenameCells(o, add.cell.id=ss$sample[i])
})
obj <- merge(objs[[1]], objs[-1])
obj <- JoinLayers(obj)
obj$condition <- factor(obj$condition, levels=c("A","C"))
obj$sample <- factor(obj$sample, levels=ss$sample)

obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern="^MT-")
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern="^RP[SL]")
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern="^HB[AB]")

md <- obj@meta.data
q <- function(x, p) round(quantile(x, p), 1)
summ <- md %>% group_by(sample, subject, condition) %>% summarise(
  cells=n(),
  nFeat_q01=q(nFeature_RNA,.01), nFeat_med=median(nFeature_RNA), nFeat_q99=q(nFeature_RNA,.99),
  nCount_q01=q(nCount_RNA,.01), nCount_med=median(nCount_RNA), nCount_q99=q(nCount_RNA,.99),
  mt_med=round(median(percent.mt),2), mt_q95=q(percent.mt,.95), mt_q99=q(percent.mt,.99),
  mt_3MAD=round(median(percent.mt)+3*mad(percent.mt),2),
  hb_q99=q(percent.hb,.99), .groups="drop")
write.csv(summ, file.path(out, "qc_summary_by_sample.csv"), row.names=FALSE)
options(width=250); print(as.data.frame(summ))

p1 <- VlnPlot(obj, c("nFeature_RNA","nCount_RNA","percent.mt","percent.ribo","percent.hb"), group.by="sample", pt.size=0, ncol=5) & theme(axis.text.x=element_text(angle=45, hjust=1))
ggsave(file.path(out, "qc_violin.png"), p1, width=20, height=5, dpi=150)
p2 <- ggplot(md, aes(nCount_RNA, nFeature_RNA, color=percent.mt)) + geom_point(size=0.2) + scale_x_log10() + scale_y_log10() + scale_color_viridis_c(limits=c(0,25), oob=scales::squish) + facet_wrap(~sample, ncol=3) + theme_bw()
ggsave(file.path(out, "qc_scatter.png"), p2, width=12, height=7, dpi=150)

saveRDS(obj, file.path(out, "obj_raw_merged.rds"))
cat("Done. Total cells:", ncol(obj), "\n")
