## Step 10: classify all testosterone-responsive genes by androgen-history behavior, and test AR peak enrichment per class
## Classes (per cell type, among genes induced/repressed consistently in all 3 hypogonadal donors):
##   Shared           eugonadal donor responds in the same direction (>= 50% of hypogonadal effect)
##   Reversed         eugonadal donor responds in the opposite direction (>= 50% of hypogonadal effect)
##   Restored         eugonadal response < 50%, eugonadal untreated level beyond all hypogonadal untreated levels and >= 60% of the way to the treated mean
##   Deprivation-induced  eugonadal response < 50%, eugonadal untreated level <= 40% of the way to the treated mean
##   Unclassified     all other responsive genes (intermediate baseline, or restored criteria only partly met)
suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(Matrix); library(msigdbr); library(dplyr); library(ggplot2); library(patchwork) })
setwd("/home/gling/scRNA_h_Claude")
out <- "results/10_classes"; dir.create(out, recursive=TRUE, showWarnings=FALSE); options(width=220)
ref <- readRDS("results/05b_soupx/obj_soupx.rds"); q <- readRDS("results/08_eugonadal/S99_annotated.rds")
shared <- readLines("ref/AR_shared_genes.txt"); cond <- readLines("ref/AR_conditional_genes.txt")
Hd <- msigdbr(species="Homo sapiens", collection="H"); TNFA <- unique(Hd$gene_symbol[Hd$gs_name == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"])
ord <- c("26S01_1","26S01_3","26S02_1","26S02_3","26S05_1","26S05_3","S99_A","S99_C")
U <- c("26S01_1","26S02_1","26S05_1"); Tr <- c("26S01_3","26S02_3","26S05_3")
pb <- function(o, ct) { m <- o@meta.data; cells <- rownames(m)[m$celltype == ct]; g <- factor(as.character(m[cells, "sample"]))
  mm <- sparse.model.matrix(~0 + g); colnames(mm) <- levels(g); as.matrix(LayerData(o, assay="RNA", layer="counts")[, cells] %*% mm) }
cts <- c("Classical_Mono","CD4_naive_T","CD4_memory_T","Treg","NK","CD8_TEM","B_cells")
ALL <- list(); ENR <- list()
for (ct in cts) {
  a <- pb(ref, ct); b <- pb(q, ct); gs <- intersect(rownames(a), rownames(b))
  y <- normLibSizes(DGEList(cbind(a[gs, ], b[gs, ])[, ord]))
  expd <- rowMeans(cpm(y)) >= 1
  l <- cpm(y, log=TRUE, prior.count=2)[expd, ]
  de <- read.csv(file.path("results/05c_DE_final", paste0(ct, "_C_vs_A_final.csv")))
  amb <- { d <- read.csv(file.path("results/05c_DE_final", paste0(ct, "_edgeR_with_ambient_flags.csv"))); d$gene[d$ambient_flag] }
  l <- l[!rownames(l) %in% amb, ]
  dh <- l[, Tr] - l[, U]; delta <- rowMeans(dh)
  consistent <- apply(sign(dh), 1, function(s) all(s == s[1]) && s[1] != 0)
  resp <- rownames(l) %in% de$gene[de$FDR < 0.10] & consistent & abs(delta) >= 0.3
  eu_ratio <- (l[, "S99_C"] - l[, "S99_A"]) / delta
  pos <- (l[, "S99_A"] - rowMeans(l[, U])) / delta
  beyond <- ifelse(delta > 0, l[, "S99_A"] > apply(l[, U], 1, max), l[, "S99_A"] < apply(l[, U], 1, min))
  cls <- ifelse(!resp, "Not responsive",
         ifelse(eu_ratio >= 0.5, "Shared", ifelse(eu_ratio <= -0.5, "Reversed",
         ifelse(pos >= 0.6 & beyond, "Restored", ifelse(pos <= 0.4, "Deprivation-induced", "Unclassified")))))
  D <- data.frame(celltype=ct, gene=rownames(l), round(l, 2), hypo_delta=round(delta, 2), eu_delta=round(l[, "S99_C"] - l[, "S99_A"], 2),
                  eu_ratio=round(eu_ratio, 2), baseline_position=round(pos, 2), class=cls,
                  AR=ifelse(rownames(l) %in% cond, "Conditional", ifelse(rownames(l) %in% shared, "Shared", "None")),
                  in_TNFA=rownames(l) %in% TNFA, check.names=FALSE)
  ALL[[ct]] <- D
  for (k in c("Restored","Deprivation-induced","Shared","Reversed","Unclassified")) for (ar in c("Shared","Conditional")) {
    inK <- D$class == k; hit <- D$AR == ar
    if (sum(inK) < 3) next
    ft <- fisher.test(table(factor(inK, c(TRUE, FALSE)), factor(hit, c(TRUE, FALSE))))
    ENR[[paste(ct, k, ar)]] <- data.frame(celltype=ct, class=k, AR_peak=ar, n_class=sum(inK), n_with_peak=sum(inK & hit),
      pct_class=round(100 * mean(hit[inK]), 1), pct_background=round(100 * mean(hit), 1), OR=round(unname(ft$estimate), 2), P=signif(ft$p.value, 2)) }
}
A <- do.call(rbind, ALL); write.csv(A, file.path(out, "gene_classes_all_celltypes.csv"), row.names=FALSE)
E <- do.call(rbind, ENR); E$FDR <- signif(p.adjust(E$P, "BH"), 2); write.csv(E, file.path(out, "AR_enrichment_by_class.csv"), row.names=FALSE)

cat("\n== Class counts per cell type (testosterone-responsive genes: FDR<0.10, consistent in 3 hypogonadal donors, |log2FC|>=0.3) ==\n")
print(as.data.frame.matrix(table(A$celltype[A$class != "Not responsive"], A$class[A$class != "Not responsive"])))
cat("\n== Direction within classes (up / down) ==\n")
R <- A[A$class != "Not responsive", ]; print(as.data.frame.matrix(table(paste(R$celltype, R$class), ifelse(R$hypo_delta > 0, "up", "down"))))
cat("\n== AR peak enrichment by class (vs all expressed genes in that cell type) ==\n"); print(E[order(E$P), ], row.names=FALSE)
cat("\n== Hallmark TNF-alpha genes: class counts ==\n"); T2 <- A[A$in_TNFA, ]; print(as.data.frame.matrix(table(T2$celltype, T2$class)))
cat("\n== Monocyte TNF-alpha genes that are responsive ==\n")
print(T2[T2$celltype == "Classical_Mono" & T2$class != "Not responsive", c("gene","hypo_delta","eu_delta","baseline_position","class","AR")][order(-T2$hypo_delta[T2$celltype == "Classical_Mono" & T2$class != "Not responsive"]), ], row.names=FALSE)
for (ct in c("Classical_Mono","CD4_naive_T","CD4_memory_T")) { cat("\n== Top genes per class:", ct, "==\n")
  X <- A[A$celltype == ct & A$class != "Not responsive", ]
  for (k in unique(X$class)) { Y <- X[X$class == k, ]; Y <- Y[order(-abs(Y$hypo_delta)), ]
    cat(sprintf("%-20s (n=%d) %s\n", k, nrow(Y), paste(sprintf("%s%s", head(Y$gene, 15), ifelse(head(Y$AR, 15) == "None", "", paste0("[", substr(head(Y$AR, 15), 1, 4), "]"))), collapse=", "))) } }

## figure: class composition and AR peak fraction
S <- R %>% count(celltype, class) %>% group_by(celltype) %>% mutate(pct=100 * n / sum(n))
S$class <- factor(S$class, levels=c("Restored","Deprivation-induced","Shared","Reversed","Unclassified"))
pal <- c("Restored"="#2F6FCF", "Deprivation-induced"="#D0402B", "Shared"="#7A7A7A", "Reversed"="#7B3FA0", "Unclassified"="#C9CDD3")
p1 <- ggplot(S, aes(celltype, pct, fill=class)) + geom_col(width=0.7, color="white", linewidth=0.3) + scale_fill_manual(values=pal, name=NULL) +
  labs(x=NULL, y="% of testosterone-responsive genes", title="Androgen-history classes of testosterone-responsive genes") +
  theme_classic(base_size=8) + theme(axis.text.x=element_text(angle=40, hjust=1, color="black"))
P <- R %>% group_by(celltype, class) %>% summarise(n=n(), Shared=100 * mean(AR == "Shared"), Conditional=100 * mean(AR == "Conditional"), .groups="drop") %>% filter(n >= 5)
bg <- A %>% group_by(celltype) %>% summarise(Shared=100 * mean(AR == "Shared"), Conditional=100 * mean(AR == "Conditional"))
P <- rbind(P[, c("celltype","class","Shared","Conditional")], data.frame(celltype=bg$celltype, class="All expressed", Shared=bg$Shared, Conditional=bg$Conditional))
Pl <- rbind(data.frame(P[, c("celltype","class")], AR="Shared", pct=P$Shared), data.frame(P[, c("celltype","class")], AR="Conditional", pct=P$Conditional))
p2 <- ggplot(Pl, aes(class, pct, color=AR)) + geom_point(size=2, position=position_dodge(0.5)) + facet_wrap(~celltype, nrow=1) +
  scale_color_manual(values=c(Shared="#2F6FCF", Conditional="#D0402B"), name="AR peak") + labs(x=NULL, y="% genes with AR peak") +
  theme_classic(base_size=8) + theme(axis.text.x=element_text(angle=60, hjust=1, color="black"), strip.background=element_blank())
ggsave("pub_PDF/FigS_response_classes.pdf", p1 / p2, width=9, height=6.5, device="pdf")
cat("\nDone.\n")
