## Step 8: Eugonadal donor (S99) +/- testosterone vs hypogonadal donors (S01, S02, S05)
## Per-donor testosterone effects with identical cell typing, gene universe and ambient filtering.
## Pre-specified primary readout: monocyte Hallmark TNF-alpha/NF-kB response (NES and mean log2FC of the full gene set).
suppressPackageStartupMessages({ library(Seurat); library(SingleCellExperiment); library(scDblFinder); library(SoupX); library(BiocParallel)
  library(edgeR); library(Matrix); library(fgsea); library(msigdbr); library(data.table); library(dplyr); library(ggplot2); library(patchwork) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/08_eugonadal"; fig <- "pub_PDF"; dir.create(out, recursive=TRUE, showWarnings=FALSE); dir.create(fig, showWarnings=FALSE)
set.seed(1234); options(width=250)
rd <- function(f) { m <- Read10X_h5(f); if (is.list(m)) m <- m[["Gene Expression"]]; m }

## ---------------- 1. Load and QC S99 (same thresholds as S01-S05) ----------------
eu <- data.frame(sample=c("S99_A","S99_C"), subject="S99", condition=c("A","C"), file=c("S99_A_sample","S99_C_sample"))
objs <- lapply(seq_len(nrow(eu)), function(i) {
  m <- rd(file.path("data", paste0(eu$file[i], "_filtered_feature_bc_matrix.h5")))
  o <- CreateSeuratObject(m, project=eu$sample[i], min.cells=0, min.features=200)
  o$sample <- eu$sample[i]; o$subject <- "S99"; o$condition <- eu$condition[i]
  RenameCells(o, add.cell.id=eu$sample[i]) })
q <- JoinLayers(merge(objs[[1]], objs[[2]]))
q[["percent.mt"]] <- PercentageFeatureSet(q, pattern="^MT-")
n0 <- table(q$sample)
q <- subset(q, cells=colnames(q)[q$nFeature_RNA >= 300 & q$nFeature_RNA <= 6500 & q$nCount_RNA <= 40000 & q$percent.mt < 5])
n1 <- table(q$sample)
sce <- SingleCellExperiment(list(counts=LayerData(q, layer="counts"))); sce$sample <- q$sample
sce <- scDblFinder(sce, samples="sample", dbr=0.04, dbr.sd=0.02, BPPARAM=MulticoreParam(4, RNGseed=1234))
q <- subset(q, cells=colnames(q)[sce$scDblFinder.class == "singlet"])
n2 <- table(q$sample)
cat("\n== S99 QC ==\n"); print(data.frame(sample=names(n0), raw=as.vector(n0), after_QC=as.vector(n1[names(n0)]), final=as.vector(n2[names(n0)])))
q <- NormalizeData(q, verbose=FALSE)

## ---------------- 2. Label transfer from the annotated hypogonadal reference ----------------
ref <- readRDS("results/05b_soupx/obj_soupx.rds"); DefaultAssay(ref) <- "RNA"
anc <- FindTransferAnchors(reference=ref, query=q, normalization.method="LogNormalize", reference.reduction="pca", dims=1:30, verbose=FALSE)
q <- TransferData(anchorset=anc, query=q, dims=1:30, verbose=FALSE,
  refdata=list(celltype=ref$celltype, celltype_fine=ref$celltype_fine, h_clusters=as.character(ref$h_clusters)))
cat("\n== Label-transfer confidence (predicted.celltype.score) ==\n"); print(summary(q$predicted.celltype.score))
q <- subset(q, cells=colnames(q)[q$predicted.celltype.score >= 0.5])
q$celltype <- q$predicted.celltype; q$celltype_fine <- q$predicted.celltype_fine; q$h_clusters <- q$predicted.h_clusters
cat("\n== S99 cells per cell type (score >= 0.5) ==\n"); print(table(q$celltype, q$condition))

## composition (fine labels), S99 log2(C/A) next to hypogonadal donors
compo <- function(md) { P <- 100 * prop.table(table(md$sample, md$celltype_fine), 1); as.data.frame.matrix(P) }
Pe <- compo(q@meta.data); Ph <- compo(ref@meta.data)
cf <- intersect(colnames(Pe), colnames(Ph))
lr <- function(P, a, c) log2((unlist(P[c, cf]) + 0.05) / (unlist(P[a, cf]) + 0.05))
CO <- data.frame(celltype=cf, S01=lr(Ph, "26S01_1", "26S01_3"), S02=lr(Ph, "26S02_1", "26S02_3"), S05=lr(Ph, "26S05_1", "26S05_3"), S99=lr(Pe, "S99_A", "S99_C"))
CO[, -1] <- round(CO[, -1], 2); write.csv(CO, file.path(out, "composition_log2ratio_by_donor.csv"), row.names=FALSE)
cat("\n== Composition, log2(T+/T-) per donor ==\n"); print(CO, row.names=FALSE)

## ---------------- 3. SoupX on S99 -> ambient genes per cell type ----------------
qc <- LayerData(q, layer="counts"); corr <- list(); rho <- c()
for (i in seq_len(nrow(eu))) {
  s <- eu$sample[i]; cells <- colnames(q)[q$sample == s]
  toc <- qc[, cells]; colnames(toc) <- sub(paste0("^", s, "_"), "", cells)
  raw <- rd(file.path("data", paste0(eu$file[i], "_raw_feature_bc_matrix.h5")))[rownames(toc), ]
  sc <- estimateSoup(SoupChannel(raw, toc, calcSoupProfile=FALSE), soupRange=c(0, 100))
  sc <- setClusters(sc, setNames(as.character(q@meta.data[cells, "h_clusters"]), colnames(toc)))
  sc2 <- tryCatch(autoEstCont(sc, doPlot=FALSE, verbose=FALSE), error=function(e) NULL)
  if (is.null(sc2)) { gl <- list(NEUT=intersect(c("MMP9","CHI3L1","S100A8","S100A9","LTF","LCN2","CAMP","CSF3R","CXCL8"), rownames(toc)))
    sc2 <- calculateContaminationFraction(sc, gl, useToEst=estimateNonExpressingCells(sc, gl), verbose=FALSE) }
  rho[s] <- round(100 * mean(sc2$metaData$rho), 2)
  a <- adjustCounts(sc2, roundToInt=TRUE, verbose=0); colnames(a) <- cells; corr[[s]] <- a }
cat("\n== S99 SoupX contamination (%) ==\n"); print(rho)
qcor <- do.call(cbind, corr)[rownames(qc), colnames(q)]

## ---------------- 4. Per-donor pseudobulk log2FC (T+ minus T-) ----------------
de_types <- c("CD4_naive_T","CD4_memory_T","Treg","MAIT","CD8_TEM","NK","NK_CD56bright","B_cells","Classical_Mono","Basophils")
hc <- LayerData(ref, assay="RNA", layer="counts"); hm <- ref@meta.data; qm <- q@meta.data
samp <- c(S01_A="26S01_1", S01_C="26S01_3", S02_A="26S02_1", S02_C="26S02_3", S05_A="26S05_1", S05_C="26S05_3", S99_A="S99_A", S99_C="S99_C")
donors <- c("S01","S02","S05","S99"); MINC <- 30
pbsum <- function(ct, s) { if (startsWith(s, "S99")) { ce <- rownames(qm)[qm$celltype == ct & qm$sample == s]; M <- qc }
  else { ce <- rownames(hm)[hm$celltype == ct & as.character(hm$sample) == s]; M <- hc }
  v <- setNames(rep(0, nrow(hc)), rownames(hc)); if (length(ce)) { r <- Matrix::rowSums(M[, ce, drop=FALSE]); g <- intersect(names(r), rownames(hc)); v[g] <- r[g] }
  list(n=length(ce), v=v) }
ambient_eu <- function(ct) { ce <- rownames(qm)[qm$celltype == ct]; if (!length(ce)) return(character(0))
  r <- Matrix::rowSums(qc[, ce, drop=FALSE]); k <- Matrix::rowSums(qcor[, ce, drop=FALSE]); names(r)[r > 0 & k / r < 0.5] }

LFC <- list(); NC <- list()
for (ct in de_types) {
  pb <- lapply(samp, function(s) pbsum(ct, s)); ncell <- sapply(pb, `[[`, "n"); NC[[ct]] <- ncell
  mat <- sapply(pb, `[[`, "v"); rownames(mat) <- rownames(hc); colnames(mat) <- names(samp)
  amb_h <- { f <- file.path("results/05c_DE_final", paste0(ct, "_edgeR_with_ambient_flags.csv")); d <- read.csv(f); d$gene[d$ambient_flag] }
  y <- normLibSizes(DGEList(mat)); keepg <- rowMeans(cpm(y)) >= 1 & !(rownames(y) %in% union(amb_h, ambient_eu(ct)))
  lc <- cpm(y[keepg, , keep.lib.sizes=FALSE], log=TRUE, prior.count=2)
  L <- sapply(donors, function(d) if (min(ncell[paste0(d, c("_A", "_C"))]) >= MINC) lc[, paste0(d, "_C")] - lc[, paste0(d, "_A")] else rep(NA, nrow(lc)))
  rownames(L) <- rownames(lc); LFC[[ct]] <- L
  write.csv(data.frame(gene=rownames(L), round(L, 4)), file.path(out, paste0(ct, "_log2FC_by_donor.csv")), row.names=FALSE)
}
cat("\n== Cells per sample and cell type ==\n"); print(do.call(rbind, NC))

## ---------------- 5. Per-donor Hallmark GSEA on log2FC ranking ----------------
Hd <- msigdbr(species="Homo sapiens", collection="H"); H <- lapply(split(Hd$gene_symbol, Hd$gs_name), unique)
G <- list()
for (ct in de_types) for (d in donors) { st <- LFC[[ct]][, d]; if (all(is.na(st))) next
  st <- sort(st + rnorm(length(st), 0, 1e-8), decreasing=TRUE)
  r <- fgseaMultilevel(H, st, minSize=15, maxSize=500, eps=0, nproc=4); r$celltype <- ct; r$donor <- d; G[[paste(ct, d)]] <- r }
G <- rbindlist(G); fwrite(G, file.path(out, "hallmark_fgsea_by_donor.csv"), sep=",", sep2=c("", ";", ""))
key <- c("HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_IL6_JAK_STAT3_SIGNALING","HALLMARK_IL2_STAT5_SIGNALING",
         "HALLMARK_INTERFERON_ALPHA_RESPONSE","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_CHOLESTEROL_HOMEOSTASIS")
NES <- dcast(G[pathway %in% key], celltype + pathway ~ donor, value.var="NES"); NES$pathway <- sub("HALLMARK_", "", NES$pathway)
NES[, (donors) := lapply(.SD, round, 2), .SDcols=donors]
NES$S99_outside_hypo_range <- with(NES, S99 > pmax(S01, S02, S05) | S99 < pmin(S01, S02, S05))
fwrite(NES, file.path(out, "key_NES_by_donor.csv"))
cat("\n== Hallmark NES per donor (T+ vs T-), key pathways ==\n"); print(NES[order(pathway, celltype)])

## ---------------- 6. Primary readout: mean log2FC of the full Hallmark TNF-alpha gene set ----------------
gs <- H[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]]
TM <- do.call(rbind, lapply(de_types, function(ct) { L <- LFC[[ct]]; g <- intersect(gs, rownames(L))
  data.frame(celltype=ct, n_genes=length(g), t(round(colMeans(L[g, , drop=FALSE]), 3))) }))
write.csv(TM, file.path(out, "TNFA_geneset_mean_log2FC_by_donor.csv"), row.names=FALSE)
cat("\n== PRIMARY: mean log2FC of Hallmark TNF-alpha genes per donor ==\n"); print(TM, row.names=FALSE)

## ---------------- 7. Concordance of S99 with hypogonadal donors (leave-one-out reference) ----------------
CC <- do.call(rbind, lapply(de_types, function(ct) { L <- LFC[[ct]]; if (any(is.na(L[1, ]))) return(NULL)
  h <- c("S01","S02","S05"); loo <- sapply(h, function(d) cor(L[, d], rowMeans(L[, setdiff(h, d)]), method="spearman"))
  eu <- mean(sapply(combn(h, 2, simplify=FALSE), function(p) cor(L[, "S99"], rowMeans(L[, p]), method="spearman")))
  data.frame(celltype=ct, hypo_LOO_min=round(min(loo), 3), hypo_LOO_max=round(max(loo), 3), S99_vs_hypo_pairs=round(eu, 3)) }))
write.csv(CC, file.path(out, "concordance_by_donor.csv"), row.names=FALSE)
cat("\n== Genome-wide concordance of T response (Spearman; hypogonadal leave-one-out vs S99) ==\n"); print(CC, row.names=FALSE)

## key genes
kg_m <- c("IL6","IL1A","IL1B","CCL2","CCL20","CXCL1","PTGS2","ICAM1","TNFAIP3","NFKBIA","ZC3H12A","TNIP1","MMP9","MT1G","ACE","ADAMDEC1","IL21R","CXCL8","IL10","TNF")
kg_t <- c("SOCS1","SOCS3","CISH","BCL3","SBNO2","PIM1","PIM2","JAK3","ZNRF1","LDLR")
pk <- function(ct, g) { L <- LFC[[ct]]; g <- intersect(g, rownames(L)); data.frame(celltype=ct, gene=g, round(L[g, , drop=FALSE], 2)) }
KG <- rbind(pk("Classical_Mono", kg_m), pk("CD4_memory_T", kg_t), pk("CD4_naive_T", kg_t), pk("Treg", kg_t))
write.csv(KG, file.path(out, "key_genes_log2FC_by_donor.csv"), row.names=FALSE)
cat("\n== Key genes, log2FC per donor ==\n"); print(KG, row.names=FALSE)

## ---------------- 8. Figures (pub_PDF) ----------------
TH <- theme_classic(base_size=8, base_family="Helvetica") + theme(axis.text=element_text(color="black"), plot.title=element_text(face="bold", size=9),
  strip.background=element_blank(), strip.text=element_text(face="bold", size=7.5))
DCOL <- c(S01="#9e9e9e", S02="#6e6e6e", S05="#3e3e3e", S99="#d0402b"); DSH <- c(S01=16, S02=17, S05=15, S99=18)
lab <- c(S01="S01 (hypogonadal)", S02="S02 (hypogonadal)", S05="S05 (hypogonadal)", S99="S99 (eugonadal)")
nice <- c(CD4_naive_T="CD4 naive T", CD4_memory_T="CD4 memory T", Treg="Treg", MAIT="MAIT", CD8_TEM="CD8 TEM", NK="NK CD56dim", NK_CD56bright="NK CD56bright",
          B_cells="B cells", Classical_Mono="Classical monocytes", Basophils="Basophils")
sv <- function(p, f, w, h) { ggsave(file.path(fig, f), p, width=w, height=h, device="pdf"); cat("  saved", f, "\n") }

nl <- melt(NES[, c("celltype", "pathway", donors), with=FALSE], id.vars=c("celltype", "pathway"), variable.name="donor", value.name="NES")
nl$ct <- factor(nice[nl$celltype], levels=nice[de_types]); nl$pathway <- gsub("_", " ", nl$pathway)
p1 <- ggplot(nl, aes(ct, NES)) + geom_hline(yintercept=0, linewidth=0.25, color="grey50") +
  geom_point(aes(color=donor, shape=donor), size=1.8, position=position_dodge(width=0.5)) + facet_wrap(~pathway, ncol=4) +
  scale_color_manual(values=DCOL, labels=lab, name=NULL) + scale_shape_manual(values=DSH, labels=lab, name=NULL) +
  labs(title="Testosterone response by donor: Hallmark NES (T+ vs T-)", x=NULL, y="NES") + TH + theme(axis.text.x=element_text(angle=60, hjust=1), legend.position="bottom")
sv(p1, "FigEU1_NES_by_donor.pdf", 9, 5.5)

tl <- melt(as.data.table(TM)[, c("celltype", donors), with=FALSE], id.vars="celltype", variable.name="donor", value.name="mlfc")
tl$ct <- factor(nice[tl$celltype], levels=nice[de_types])
p2 <- ggplot(tl, aes(ct, mlfc)) + geom_hline(yintercept=0, linewidth=0.25, color="grey50") +
  geom_point(aes(color=donor, shape=donor), size=2, position=position_dodge(width=0.5)) +
  scale_color_manual(values=DCOL, labels=lab, name=NULL) + scale_shape_manual(values=DSH, labels=lab, name=NULL) +
  labs(title="Hallmark TNF-alpha/NF-kB gene set: mean log2FC (T+ vs T-) per donor", x=NULL, y="Mean log2FC") + TH + theme(axis.text.x=element_text(angle=45, hjust=1))
sv(p2, "FigEU2_TNFA_meanLFC_by_donor.pdf", 6, 3.4)

le <- strsplit(fread("results/06_GSEA/ALL_fgsea_results.csv")[celltype == "Classical_Mono" & pathway == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"]$leadingEdge, ";")[[1]]
L <- LFC[["Classical_Mono"]]; g <- intersect(le, rownames(L)); M <- L[g, donors]
gord <- g[order(rowMeans(M[, c("S01","S02","S05")]))]
hl <- data.frame(gene=factor(rep(g, 4), levels=gord), donor=factor(rep(donors, each=length(g)), levels=donors), v=as.vector(M))
lim <- max(abs(quantile(hl$v, c(0.02, 0.98), na.rm=TRUE)))
p3 <- ggplot(hl, aes(donor, gene, fill=v)) + geom_tile(color="white", linewidth=0.2) +
  scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", limits=c(-lim, lim), oob=scales::squish, name="log2FC\n(T+ vs T-)") +
  scale_x_discrete(labels=c(S01="S01", S02="S02", S05="S05", S99="S99\n(eugonadal)")) +
  labs(title="Classical monocytes: TNF-alpha leading-edge genes", x=NULL, y=NULL) + TH + theme(axis.text.y=element_text(face="italic", size=5.5), axis.line=element_blank(), axis.ticks=element_blank())
sv(p3, "FigEU3_Mono_TNFA_leadingedge_by_donor.pdf", 3.6, 0.11 * length(g) + 1.4)

kl <- melt(as.data.table(KG), id.vars=c("celltype", "gene"), variable.name="donor", value.name="lfc")
kl$ct <- factor(nice[kl$celltype], levels=nice[c("Classical_Mono","CD4_naive_T","CD4_memory_T","Treg")])
kl$gene <- factor(kl$gene, levels=unique(c(kg_m, kg_t)))
p4 <- ggplot(kl, aes(gene, lfc)) + geom_hline(yintercept=0, linewidth=0.25, color="grey50") +
  geom_point(aes(color=donor, shape=donor), size=1.5, position=position_dodge(width=0.6)) + facet_wrap(~ct, scales="free_x", ncol=2) +
  scale_color_manual(values=DCOL, labels=lab, name=NULL) + scale_shape_manual(values=DSH, labels=lab, name=NULL) +
  labs(title="Key testosterone-responsive genes by donor", x=NULL, y="log2FC (T+ vs T-)") + TH +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, face="italic"), legend.position="bottom")
sv(p4, "FigEU4_key_genes_by_donor.pdf", 8, 5.5)

saveRDS(q, file.path(out, "S99_annotated.rds"))
cat("\nDone.\n")
