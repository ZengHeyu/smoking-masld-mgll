# G-M4-7: 复核 ComBat 校正前后 PCA（图 F3A/B）的输入与主成分方向
# 用法: Rscript --vanilla code/M4_targets/06_pca_prepost.R <step8_dir> <out_dir>
#   step8_dir 默认 Rwork/repro/v2/01_bulk/step8（含 merge.preNorm.txt/merge.normalize.txt/
#   GSE63067.normalize.txt/GSE89632.normalize.txt 与旧 coords_*.csv）
# 口径与归档 PCA.R 一致: read.table(header=TRUE,row.names=1) 后 t() → prcomp() → predict()
#   Type = gsub("(.*?)_.*", "\\1", rownames)（样本名首段队列）
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
step8 <- if (length(args) >= 1) args[1] else "Rwork/repro/v2/01_bulk/step8"
outdir <- if (length(args) >= 2) args[2] else "upstream_repro_20261223/out/M4_pca"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

rd <- function(f) {
  dt <- fread(f, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  rn <- as.character(dt[[1]]); dt <- dt[, -1, drop = FALSE]
  rownames(dt) <- rn
  as.matrix(dt)
}

res <- list(); coords <- list()
for (nm in c("preNorm", "normalzie")) {
  f <- file.path(step8, if (nm == "preNorm") "merge.preNorm.txt" else "merge.normalize.txt")
  rt <- rd(f)
  stopifnot(!anyNA(rt))
  data <- t(rt)
  Project <- sub("_.*", "", rownames(data))
  pca <- prcomp(data)
  pred <- predict(pca)
  ve <- summary(pca)$importance[2, 1:5]
  df <- data.frame(sample = rownames(data), PC1 = pred[, 1], PC2 = pred[, 2], Type = Project,
                   stringsAsFactors = FALSE)
  coords[[nm]] <- df
  write.csv(df, file.path(outdir, paste0("coords_", nm, "_rerun.csv")), row.names = FALSE, quote = FALSE)
  old <- read.csv(file.path(step8, paste0("coords_", if (nm == "preNorm") "preNorm" else "normalzie", ".csv")),
                  check.names = FALSE, stringsAsFactors = FALSE)
  m <- merge(df, old, by = "sample", suffixes = c("_new", "_old"))
  r1 <- cor(m$PC1_new, m$PC1_old); r2 <- cor(m$PC2_new, m$PC2_old)
  # 方向：同号/反号（prcomp 的主成分符号由算法决定，比较时允许整体翻符号）
  s1 <- sign(m$PC1_new[1] * m$PC1_old[1]); s2 <- sign(m$PC2_new[1] * m$PC2_old[1])
  d1 <- max(abs(m$PC1_new * s1 - m$PC1_old)); d2 <- max(abs(m$PC2_new * s2 - m$PC2_old))
  res[[nm]] <- data.frame(matrix = nm, n_genes = nrow(rt), n_samples = ncol(rt), n_matched = nrow(m),
                          var_PC1 = ve[1], var_PC2 = ve[2], var_PC3 = ve[3], var_PC4 = ve[4], var_PC5 = ve[5],
                          cor_PC1 = r1, cor_PC2 = r2, pc1_sign = s1, pc2_sign = s2,
                          maxabs_PC1_after_sign = d1, maxabs_PC2_after_sign = d2,
                          type_equal = all(m$Type_new == m$Type_old))
  cat(sprintf("[%s] %d genes x %d samples; var PC1=%.4f PC2=%.4f; cor PC1=%.6f PC2=%.6f; sign=%+d/%+d; max|diff| after sign %.3e / %.3e; type equal=%s\n",
              nm, nrow(rt), ncol(rt), ve[1], ve[2], r1, r2, s1, s2, d1, d2, all(m$Type_new == m$Type_old)))
}
tab <- do.call(rbind, res)
write.table(tab, file.path(outdir, "PCA_rerun_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# --- 输入来源核对：按归档 sva.R 的 ①-③ 步从两队列 normalize 表重建 merge.preNorm ——
# 归档 sva.R（pipeline_from_raw_20261217/02_bulk_ML/scripts/reference/Rwork_v2_01_bulk/sva.R）：
#   两表基因名并集→交集 interGenes → avereps 去重复 → 列名加 "队列_" 前缀 → cbind → 写 merge.preNorm；
#   再 ComBat(allTab, batchType, par.prior=TRUE) 写 merge.normalize。
suppressMessages(library(limma))
rd2 <- function(f) {   # 读两队列 normalize 表: 第一列 id, 其余样本
  dt <- fread(f, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  rn <- as.character(dt[[1]]); m <- as.matrix(dt[, -1, drop = FALSE]); rownames(m) <- rn; m
}
a <- rd2(file.path(step8, "GSE63067.normalize.txt")); b <- rd2(file.path(step8, "GSE89632.normalize.txt"))
pre <- rd(file.path(step8, "merge.preNorm.txt")); post <- rd(file.path(step8, "merge.normalize.txt"))
inter <- Reduce(intersect, list(unique(rownames(a)), unique(rownames(b))))
line <- c()
line <- c(line, sprintf("GSE63067.normalize: %d genes x %d samples (duplicated gene ids=%d); GSE89632.normalize: %d x %d (dup=%d); interGenes=%d",
                        nrow(a), ncol(a), sum(duplicated(rownames(a))), nrow(b), ncol(b), sum(duplicated(rownames(b))), length(inter)))
aa <- avereps(a); bb <- avereps(b)
colnames(aa) <- paste0("GSE63067_", colnames(aa)); colnames(bb) <- paste0("GSE89632_", colnames(bb))
cb <- cbind(aa[inter, , drop = FALSE], bb[inter, , drop = FALSE])
if (identical(colnames(cb), colnames(pre))) {
  d <- max(abs(cb[rownames(pre), ] - pre))
  line <- c(line, sprintf("merge.preNorm == sva.R cbind(avereps(GSE63067), avereps(GSE89632))[interGenes]: max|diff|=%.3e (same rownames=%s)", d, identical(rownames(cb), rownames(pre))))
} else line <- c(line, "sva.R 重建矩阵列名与 merge.preNorm 不一致: FALSE")
# ComBat 口径：仅核对形状/范围，不重跑 ComBat（sva 包）+ 我们重跑 PCA 用归档 merge.normalize
line <- c(line, sprintf("merge.preNorm dims=%dx%d; merge.normalize dims=%dx%d; same dimnames=%s",
                        nrow(pre), ncol(pre), nrow(post), ncol(post), identical(dimnames(pre), dimnames(post))))
line <- c(line, paste("sample groups (merge.normalize):",
                      paste(names(table(sub("_.*", "", colnames(post)))), table(sub("_.*", "", colnames(post))), collapse = "; ")))
writeLines(line, file.path(outdir, "PCA_input_check.txt"))
cat(line, sep = "\n")
cat("DONE\n")
