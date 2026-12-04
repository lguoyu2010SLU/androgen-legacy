suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork); library(dplyr) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/06_figures"; dir.create(out, recursive=TRUE, showWarnings=FALSE)
obj <- readRDS("results/04_annot/obj_annotated.rds")

major <- c("4"="CD4 naive T","13"="CD4 naive T","1"="CD4 memory T","11"="CD4 memory T","8"="Treg","7"="MAIT","2"="CD8 effector memory T","10"="Other T",
           "0"="NK CD56dim","12"="NK CD56dim","15"="NK CD56dim","9"="NK CD56bright",
           "6"="B cells","19"="Plasmablasts","3"="Monocytes","14"="Monocytes","5"="Basophils","16"="Neutrophils","18"="pDC","17"="Platelets")
lv <- c("CD4 naive T","CD4 memory T","Treg","MAIT","CD8 effector memory T","Other T","NK CD56dim","NK CD56bright","B cells","Plasmablasts","Monocytes","Basophils","Neutrophils","pDC","Platelets")
pal <- c("CD4 naive T"="#9ecae1","CD4 memory T"="#3182bd","Treg"="#08519c","MAIT"="#41ab5d","CD8 effector memory T"="#006d2c","Other T"="#bdbdbd",
         "NK CD56dim"="#807dba","NK CD56bright"="#3f007d","B cells"="#fd8d3c","Plasmablasts"="#a63603",
         "Monocytes"="#e31a1c","Basophils"="#8c510a","Neutrophils"="#fb9a99","pDC"="#f781bf","Platelets"="#4d4d4d")
obj$major <- factor(unname(major[as.character(obj$h_clusters)]), levels=lv)
n <- table(obj$major); print(n)
lab_n <- setNames(paste0(names(n), " (n=", format(as.vector(n), big.mark=","), ")"), names(n))
obj$condition_lab <- factor(ifelse(obj$condition=="A","Condition A","Condition C"), levels=c("Condition A","Condition C"))
write.csv(data.frame(cluster=names(major), major_celltype=unname(major)), file.path(out, "cluster_to_major_celltype.csv"), row.names=FALSE)

th <- theme_classic(base_size=9, base_family="Helvetica") + theme(plot.title=element_text(face="bold", size=10, hjust=0), axis.text=element_text(color="black"))
rd <- c(1500,1500)

pA <- DimPlot(obj, reduction="umap_h", group.by="major", cols=pal, label=TRUE, repel=TRUE, label.size=2.6, raster=TRUE, raster.dpi=rd, pt.size=1.2) +
  scale_color_manual(values=pal, labels=lab_n, name=NULL) + guides(color=guide_legend(override.aes=list(size=3), ncol=1)) +
  labs(title="A   Major cell types", x="UMAP 1", y="UMAP 2") + th + theme(legend.text=element_text(size=7), legend.key.size=unit(0.35,"cm"))

pB <- DimPlot(obj, reduction="umap_h", group.by="major", split.by="condition_lab", cols=pal, raster=TRUE, raster.dpi=rd, pt.size=1.2) +
  labs(title="B   Cell types by condition", x="UMAP 1", y="UMAP 2") + th + NoLegend() + theme(strip.text=element_text(size=9, face="bold"), strip.background=element_blank())

mk <- c("CD3E","CD4","CCR7","LRRN3","IL7R","CD40LG","FOXP3","IL2RA","CXCR6","CCR6","KLRB1","CD8A","GZMH","ZNF683","FCGR3A","KLRF1","NCAM1","KIT","MS4A1","CD79A","PAX5","JCHAIN","MZB1","CD14","LYZ","CD163","CPA3","GATA2","CLC","CSF3R","CXCL8","LILRA4","LRRC26","GP1BB","MPL")
mk <- intersect(mk, rownames(obj))
Idents(obj) <- "major"
pC <- DotPlot(obj, features=mk, cols=c("grey90","#08306b"), dot.scale=4, group.by="major") + RotatedAxis() +
  scale_y_discrete(limits=rev(lv)) + labs(title="C   Canonical markers", x=NULL, y=NULL) + th +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, face="italic", size=7), axis.text.y=element_text(size=7.5), legend.text=element_text(size=7), legend.title=element_text(size=7.5))

comp <- obj@meta.data %>% count(subject, condition, major) %>% group_by(subject, condition) %>% mutate(pct=100*n/sum(n)) %>% ungroup() %>% mutate(xlab=paste(subject, condition))
comp$xlab <- factor(comp$xlab, levels=as.vector(t(outer(sort(unique(comp$subject)), c("A","C"), paste))))
pD <- ggplot(comp, aes(xlab, pct, fill=major)) + geom_col(width=0.8, color="white", linewidth=0.1) + scale_fill_manual(values=pal, name=NULL) +
  scale_y_continuous(expand=c(0,0)) + labs(title="D   Composition by sample", x=NULL, y="% of cells") + th + theme(axis.text.x=element_text(angle=45, hjust=1), legend.position="none")

pdf_save <- function(p, f, w, h) ggsave(file.path(out, f), p, width=w, height=h, device=cairo_pdf)
pdf_save(pA, "panelA_umap_celltypes.pdf", 7, 5.5)
pdf_save(pB, "panelB_umap_by_condition.pdf", 8, 4)
pdf_save(pC, "panelC_dotplot_markers.pdf", 9, 4.5)
pdf_save(pD, "panelD_composition.pdf", 4, 4.5)
fig <- (pA | pD) / pB / pC + plot_layout(heights=c(1.3, 0.9, 0.9), widths=c(2.2, 1))
pdf_save(fig, "Fig_celltype_annotation.pdf", 11, 15)
write.csv(comp, file.path(out, "composition_major_by_sample.csv"), row.names=FALSE)
cat("Done.\n")
