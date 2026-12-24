# M5 S13 probe: rebuild 3-gene / 4-gene XGBoost AUCs on 3 cohorts.
# 目的: 历史 S13 原训练脚本缺失；本脚本用可核的输入 + 候选预处理/超参网格尝试重建 12 个 AUC，
#       结果只用于判断能否复现，不冒称原脚本。
# 输入: Rwork 的 legacy59 归一化矩阵、GSE33814 / GSE48452 基因矩阵、data/M5_ml/s13/s13_samples.csv
# 输出: out/M5_ml/s13_probe_grid.csv, s13_probe_top.csv
suppressPackageStartupMessages({ library(sva); library(xgboost); library(pROC) })

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(name, default) { i <- match(name, args); if (!is.na(i) && length(args) >= i + 1) args[i + 1] else default }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, "..", ".."), mustWork = TRUE)
ws <- normalizePath(file.path(root, ".."), mustWork = TRUE)
outdir <- normalizePath(getarg("--outdir", file.path(root, "out", "M5_ml")), mustWork = FALSE)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

samp <- read.csv(file.path(root, "data", "M5_ml", "s13", "s13_samples.csv"), stringsAsFactors = FALSE)
genes4 <- c("CHRNB1", "MGLL", "USP30", "HTR2B")

read_mat <- function(path) {
  d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  rn <- d[[1]]; m <- as.matrix(d[, -1, drop = FALSE]); storage.mode(m) <- "double"
  rownames(m) <- rn; m
}
cat("reading matrices...\n")
disc <- read_mat(file.path(ws, "Rwork", "repro", "v2", "01_bulk", "legacy59", "merge.normalize.59.txt"))
g338 <- read_mat(file.path(ws, "Rwork", "repro", "v2", "01_bulk", "out", "geneMatrix", "GSE33814.geneMatrix.txt"))
g484 <- read_mat(file.path(ws, "Rwork", "repro", "v2", "01_bulk", "out", "geneMatrix", "GSE48452.geneMatrix.txt"))
common <- Reduce(intersect, list(rownames(disc), rownames(g338), rownames(g484)))
cat("dims", dim(disc), dim(g338), dim(g484), "common genes", length(common), "\n")
stopifnot(all(genes4 %in% common))

# assemble matrices in sample order of samp
labs <- split(samp, samp$cohort)
getmat <- function(co) {
  s <- labs[[co]]; mm <- switch(co, Discovery = disc, GSE33814 = g338, GSE48452 = g484)
  stopifnot(all(s$sample %in% colnames(mm)))
  mm[common, s$sample, drop = FALSE]
}
mats <- setNames(lapply(c("Discovery", "GSE33814", "GSE48452"), getmat), c("Discovery", "GSE33814", "GSE48452"))
batch <- factor(rep(c("Discovery", "GSE33814", "GSE48452"), times = sapply(mats, ncol)))
comb <- do.call(cbind, mats)
cat("combined", dim(comb), "batch table:"); print(table(batch))

cat("ComBat...\n")
cb <- ComBat(dat = comb, batch = batch, par.prior = TRUE, mod = NULL)
cat("ComBat done; any NA?", anyNA(cb), "\n")
cat("ComBat with ref.batch=Discovery...\n")
cbref <- ComBat(dat = comb, batch = batch, par.prior = TRUE, mod = NULL, ref.batch = "Discovery")
cat("ref ComBat done; any NA?", anyNA(cbref), "\n")

zrow <- function(m) t(scale(t(m)))            # per-gene z across samples in m
zcol <- function(m) {                          # per-cohort z (each sample column), per gene
  for (co in names(mats)) { idx <- which(batch == co); m[, idx] <- t(scale(t(m[, idx, drop = FALSE]))) }
  m
}
freeze <- function(m, ref) {                    # z using Discovery mean/sd applied to all
  rr <- mats[["Discovery"]]; mu <- rowMeans(rr); sdv <- apply(rr, 1, sd)
  (m - mu) / sdv
}

variants <- list(
  A_ComBat_wholez = zrow(cb),                  # 原流程候选: joint ComBat + whole-batch z
  B1_percohort_z = zcol(comb),                 # 每队列 z (无 ComBat)
  B2_ComBat_percohort_z = zcol(cb),            # joint ComBat 后每队列 z
  B3_frozen_z = freeze(comb, "Discovery"),      # Discovery 均值/SD 冻结
  B4_ComBat_frozen_z = freeze(cb, "Discovery"), # joint ComBat 后 Discovery 参数冻结
  C_pooled_z = zrow(comb),                     # 不做 ComBat，三队列合并后整批 z (全队列共用均值/SD)
  D_ComBat_global_raw_z = zrow(cb)             # 同 A（占位，保持可读）
)
variants$D_ComBat_global_raw_z <- NULL
variants$E_ComBatRef_wholez <- zrow(cbref)
variants$F_ComBatRef_percohort_z <- zcol(cbref)

targets <- list(`3` = list(A = c(0.848, 0.529, 0.581), B = c(0.937, 0.244, 0.615)),
                `4` = list(A = c(0.884, 0.891, 0.536), B = c(0.923, 0.311, 0.591)))
cohorts <- c("Discovery", "GSE33814", "GSE48452")
idx <- lapply(cohorts, function(co) which(batch == co)); names(idx) <- cohorts

auc1 <- function(y, s) as.numeric(auc(roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE)))

grid <- expand.grid(depth = c(1, 2, 3), eta = c(0.05, 0.1, 0.3, 1), rounds = c(2, 3, 5, 8, 10, 15, 20, 30, 50, 80, 100),
                    stringsAsFactors = FALSE)
res <- list(); k <- 0
for (vn in names(variants)) {
  V <- variants[[vn]]
  if (anyNA(V)) { cat("skip NA", vn, "\n"); next }
  for (ng in c(3, 4)) {
    gs <- genes4[seq_len(ng)]
    X <- t(V[gs, , drop = FALSE])
    colnames(X) <- gs
    yall <- samp$label
    for (r in seq_len(nrow(grid))) {
      p <- grid[r, ]
      set.seed(123456)
      fit <- xgb.train(params = list(max_depth = p$depth, eta = p$eta, nthread = 2,
                                     objective = "binary:logistic", eval_metric = "auc"),
                       data = xgb.DMatrix(X[idx$Discovery, , drop = FALSE], label = yall[idx$Discovery]),
                       nrounds = p$rounds, verbose = 0)
      pr <- predict(fit, xgb.DMatrix(X))
      a <- sapply(cohorts, function(co) auc1(yall[idx[[co]]], pr[idx[[co]]]))
      k <- k + 1
      res[[k]] <- data.frame(variant = vn, ngenes = ng, depth = p$depth, eta = p$eta, rounds = p$rounds,
                             auc_train = unname(a["Discovery"]), auc_33814 = unname(a["GSE33814"]),
                             auc_48452 = unname(a["GSE48452"]))
    }
  }
  cat("variant done:", vn, "\n")
}
res <- do.call(rbind, res)
write.csv(res, file.path(outdir, "s13_probe_grid.csv"), row.names = FALSE)

# score distance to the 12 published values: A-variant -> targets A; B* -> targets B (compare to both).
score_set <- function(df, tg) {
  # tg: named vector of 6 values for a variant family? here we compute per ngenes triples
  d <- sweep(as.matrix(df[, c("auc_train", "auc_33814", "auc_48452")]), 2, tg, "-")
  sqrt(rowMeans(d^2))
}
res$rmse_vs_A <- NA_real_; res$rmse_vs_B <- NA_real_
for (ng in c(3, 4)) for (i in which(res$ngenes == ng)) {
  res$rmse_vs_A[i] <- sqrt(mean((as.numeric(res[i, c("auc_train", "auc_33814", "auc_48452")]) - targets[[as.character(ng)]]$A)^2))
  res$rmse_vs_B[i] <- sqrt(mean((as.numeric(res[i, c("auc_train", "auc_33814", "auc_48452")]) - targets[[as.character(ng)]]$B)^2))
}
res$rmse_best <- with(res, ifelse(rmse_vs_A <= rmse_vs_B, rmse_vs_A, rmse_vs_B))
res$fit_family <- ifelse(res$rmse_vs_A <= res$rmse_vs_B, "A", "B")
top <- res[order(res$rmse_best), ]
write.csv(top, file.path(outdir, "s13_probe_top.csv"), row.names = FALSE)
cat("\nTOP 20 overall:\n"); print(head(top, 20), row.names = FALSE)
cat("\nBEST per variant x ngenes:\n")
agg <- aggregate(rmse_best ~ variant + ngenes, data = res, FUN = min)
print(agg[order(agg$variant, agg$ngenes), ], row.names = FALSE)
cat("DONE probe\n")
