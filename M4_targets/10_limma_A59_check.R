# 10_limma_A59_check.R
# G-M4-1: 复核 59 例发现队列 limma 阈值边界（1543 up / 985 down 还是 1542）。
# 输入：
#   review/逐图归档/数据和历史输出/34846_discovery_59_post_combat_16013x59.tsv（59 例 ComBat 后矩阵）
#   review/逐图归档/数据和历史输出/34848_limma_A59.tsv（复核稿，顶层表）
#   data/M4_targets/all59.txt（冻结历史 all59 表，含 1543 up / 986 down）
# 动作：从 34846 矩阵按列名 Control/Treat 独立 lmFit + contrasts + eBayes + topTable(confint=TRUE)，
#       比较 34848 / all59.txt 的 logFC、t、P、adj.P，并数阈值边界基因。
# 用法（cwd = workspace 根）：
#   Rscript --vanilla code/M4_targets/10_limma_A59_check.R <matrix_59.tsv> <limma_A59.tsv> <all59.txt> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
mat_file <- if (length(args) >= 1) args[[1]] else "data/M4_targets/discovery_59_post_combat_16013x59.tsv"
lim_file <- if (length(args) >= 2) args[[2]] else "data/M4_targets/34848_limma_A59.tsv"
all_file <- if (length(args) >= 3) args[[3]] else "data/M4_targets/all59.txt"
out_dir  <- if (length(args) >= 4) args[[4]] else "upstream_repro_20261223/out/M4_limma_threshold"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({library(data.table); library(limma)})

m <- fread(mat_file, data.table = FALSE)
gn <- m[[1]]
X <- as.matrix(m[, -1, drop = FALSE]); rownames(X) <- gn
cn <- colnames(X)
grp <- ifelse(grepl("Treat", cn), "Treat", ifelse(grepl("Control", cn), "Control", NA))
cat("[matrix]", nrow(X), "x", ncol(X), " | Treat:", sum(grp == "Treat", na.rm = TRUE),
    " Control:", sum(grp == "Control", na.rm = TRUE), " NA group:", sum(is.na(grp)), "\n")
stopifnot(!any(is.na(grp)))

design <- model.matrix(~0 + factor(grp, levels = c("Control", "Treat")))
colnames(design) <- c("Control", "Treat")
fit <- lmFit(X, design)
fit2 <- contrasts.fit(fit, makeContrasts(Treat - Control, levels = design))
fit2 <- eBayes(fit2)
tt <- topTable(fit2, number = Inf, adjust = "fdr", confint = TRUE, sort.by = "P")
tt$gene <- rownames(tt)
cat("[fit] ebayes df.prior:", fit2$df.prior, " s2.prior:", fit2$s2.prior, "\n")
cat("[fit] SDHAF1:", sprintf("logFC=%.12f t=%.12f P=%.12g adj.P=%.12g", tt["SDHAF1","logFC"], tt["SDHAF1","t"], tt["SDHAF1","P.Value"], tt["SDHAF1","adj.P.Val"]), "\n")
cat("[fit] RAB36 :", sprintf("logFC=%.12f t=%.12f P=%.12g adj.P=%.12g", tt["RAB36","logFC"], tt["RAB36","t"], tt["RAB36","P.Value"], tt["RAB36","adj.P.Val"]), "\n")

up <- tt$logFC >= 0.25 & tt$adj.P.Val < 0.05
dn <- tt$logFC <= -0.25 & tt$adj.P.Val < 0.05
cat("[fit counts] up:", sum(up), " down:", sum(dn), " total:", sum(up | dn), "\n")

# 与 34848 对照
L <- fread(lim_file, data.table = FALSE)
cat("[34848] shape", paste(dim(L), collapse = "x"), " cols:", paste(colnames(L), collapse = ","), "\n")
rownames(L) <- L$gene
common <- intersect(tt$gene, L$gene)
d <- data.frame(gene = common,
                d_logFC = tt[common, "logFC"] - L[common, "logFC"],
                d_t = tt[common, "t"] - L[common, "t"],
                d_P = tt[common, "P.Value"] - L[common, "P.Value"],
                d_adj = tt[common, "adj.P.Val"] - L[common, "adj.P.Val"],
                d_B = tt[common, "B"] - L[common, "B"])
cat("[vs 34848] n common:", length(common),
    " max|dlogFC|:", max(abs(d$d_logFC)),
    " max|dt|:", max(abs(d$d_t)),
    " max|dP|:", max(abs(d$d_P)),
    " max|dadjP|:", max(abs(d$d_adj)),
    " max|dB|:", max(abs(d$d_B)), "\n")

# 与 all59 对照
A <- fread(all_file, data.table = FALSE)
cat("[all59] shape", paste(dim(A), collapse = "x"), " cols:", paste(colnames(A), collapse = ","), "\n")
rownames(A) <- A[[1]]
ca <- intersect(tt$gene, rownames(A))
cat("[vs all59] n common:", length(ca),
    " max|dlogFC|:", max(abs(tt[ca, "logFC"] - A[ca, "logFC"])),
    " max|dt|:", max(abs(tt[ca, "t"] - A[ca, "t"])),
    " max|dP|:", max(abs(tt[ca, "P.Value"] - A[ca, "P.Value"])),
    " max|dadjP|:", max(abs(tt[ca, "adj.P.Val"] - A[ca, "adj.P.Val"])), "\n")
for (g in c("SDHAF1", "RAB36")) {
  cat("  ", g, "fit:", sprintf("%.8f / %.8f / %.8f", tt[g,"logFC"], tt[g,"P.Value"], tt[g,"adj.P.Val"]),
      "| all59:", sprintf("%.8f / %.8f / %.8f", A[g,"logFC"], A[g,"P.Value"], A[g,"adj.P.Val"]),
      "| 34848:", sprintf("%.8f / %.8f / %.8f", L[g,"logFC"], L[g,"P.Value"], L[g,"adj.P.Val"]), "\n")
}

# 阈值边界（任一表在阈值的 0.001 宽容内）
bnd <- tt[abs(tt$logFC - 0.25) < 0.001 | abs(tt$logFC + 0.25) < 0.001, c("gene","logFC","P.Value","adj.P.Val")]
fwrite(bnd, file.path(out_dir, "boundary_genes_fit.tsv"), sep = "\t")
fwrite(tt[, c("gene","logFC","CI.L","CI.R","AveExpr","t","P.Value","adj.P.Val","B")], file.path(out_dir, "limma_A59_refit.tsv"), sep = "\t")

res <- data.frame(metric = c("n_genes","n_samples","n_Treat","n_Control","up","down","total",
                             "max_abs_dlogFC_vs_34848","max_abs_dt_vs_34848","max_abs_dadjP_vs_34848",
                             "max_abs_dlogFC_vs_all59","max_abs_dadjP_vs_all59"),
                  value = c(nrow(tt), ncol(X), sum(grp=="Treat"), sum(grp=="Control"), sum(up), sum(dn), sum(up|dn),
                            max(abs(d$d_logFC)), max(abs(d$d_t)), max(abs(d$d_adj)),
                            max(abs(tt[ca,"logFC"] - A[ca,"logFC"])), max(abs(tt[ca,"adj.P.Val"] - A[ca,"adj.P.Val"]))))
fwrite(res, file.path(out_dir, "limma_A59_refit_summary.tsv"), sep = "\t")
print(res)
cat("DONE\n")
