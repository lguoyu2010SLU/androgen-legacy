## Step 11: do genes near conditional (eugonadal-specific) AR peaks respond differently to testosterone
## than genes near constitutive (shared) AR peaks?  Uses the Step 10 output; no re-pseudobulking needed.
setwd("/home/gling/scRNA_h_Claude")
out <- "results/11_cond_vs_shared"; dir.create(out, recursive = TRUE, showWarnings = FALSE); options(width = 200)
A <- read.csv("results/10_classes/gene_classes_all_celltypes.csv", check.names = FALSE, stringsAsFactors = FALSE)
U  <- c("26S01_1", "26S02_1", "26S05_1")   # untreated
Tr <- c("26S01_3", "26S02_3", "26S05_3")   # testosterone
# response = mean over the 3 hypogonadal donors of |treated - untreated| log2CPM (within-donor)
A$mean_abs <- rowMeans(abs(as.matrix(A[, Tr]) - as.matrix(A[, U])))
A$abs_of_mean <- abs(A$hypo_delta)          # metric used in the first (descriptive) summary
A$expr <- rowMeans(A[, c(U, Tr)])            # mean log2CPM, used as covariate
cts <- c("CD4_naive_T", "CD4_memory_T", "Treg", "CD8_TEM", "NK", "B_cells", "Classical_Mono")
res <- do.call(rbind, lapply(cts, function(ct) {
  X <- A[A$celltype == ct & A$AR %in% c("Conditional", "Shared"), ]
  X$cond <- as.integer(X$AR == "Conditional")
  c_ <- X$mean_abs[X$cond == 1]; s_ <- X$mean_abs[X$cond == 0]
  w <- wilcox.test(c_, s_)
  m <- summary(lm(log1p(mean_abs) ~ cond + expr, data = X))$coefficients
  data.frame(celltype = ct, n_conditional = length(c_), n_shared = length(s_),
             median_cond = round(median(c_), 3), median_shared = round(median(s_), 3),
             median_absOfMean_cond = round(median(X$abs_of_mean[X$cond == 1]), 3),
             median_absOfMean_shared = round(median(X$abs_of_mean[X$cond == 0]), 3),
             wilcox_P = signif(w$p.value, 2),
             lm_cond_coef = round(m["cond", "Estimate"], 3), lm_cond_P = signif(m["cond", "Pr(>|t|)"], 2))
}))
res$wilcox_FDR <- signif(p.adjust(res$wilcox_P, "BH"), 2); res$lm_FDR <- signif(p.adjust(res$lm_cond_P, "BH"), 2)
print(res, row.names = FALSE)
write.csv(res, file.path(out, "conditional_vs_shared_response.csv"), row.names = FALSE)

## per-gene table and plot so you can inspect the data
G <- A[A$AR %in% c("Conditional", "Shared") & A$celltype %in% cts,
       c("celltype", "gene", "AR", "mean_abs", "hypo_delta", "eu_delta", "expr", "class")]
write.csv(G, file.path(out, "per_gene_response_by_AR_peak.csv"), row.names = FALSE)
suppressPackageStartupMessages(library(ggplot2))
p <- ggplot(G, aes(AR, mean_abs, fill = AR)) + geom_violin(scale = "width", linewidth = 0.3) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  facet_wrap(~celltype, nrow = 1) + scale_y_continuous(trans = "log1p") +
  scale_fill_manual(values = c(Conditional = "#D0402B", Shared = "#2F6FCF"), guide = "none") +
  labs(x = NULL, y = "Mean per-donor |log2FC| (testosterone vs untreated)") + theme_classic(base_size = 8)
ggsave(file.path(out, "conditional_vs_shared_response.pdf"), p, width = 9, height = 3)
cat("\nDone. Outputs in", out, "\n")
