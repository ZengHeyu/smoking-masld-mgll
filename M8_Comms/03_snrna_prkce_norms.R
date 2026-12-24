#!/usr/bin/env Rscript
# 03_snrna_prkce_norms.R
# M8-2 / FS14A snRNA：两队列 (GSE289173 QC_main 36321 肝细胞; GSE202379 QC_main 40892 肝细胞)
#   供体 pseudobulk 上 MGLL vs PRKCE 的归一化敏感性（偏 Spearman + OLS HC3）。
# 输入：out/M8_Comms_snrna/pseudobulk_counts_*_qc_main.rds（02 产出）
#       out/M6_singlecell/gse289173_donor_covariates_qc36321.tsv
#       out/M6_singlecell/gse202379_donor_covariates_repro.tsv
# 归一化：与 bulk 脚本同一套：全基因 pseudobulk；TMM / RLE / upperquartile 用 edgeR，
#       可选先 filterByExpr(y, group = stage)（TRY_FILTER=1）；rawCPM=log2(count/colSums*1e6+1)（未过滤）。
# 模型：crude = ~1；stage_umi = ~ factor(stage) + log10_median_UMI；
#       primary_full = ~ factor(stage) + log10_median_UMI + factor(sex) + zonation_6g。
# 注意：我们复现的 zonation_6g（M6 06/05）与 dcy Fig6F 供体表的 zonation_6g 并非同一版本（M6 已知），
#       因此 primary_full 的 zonation 列使用的是「06/05 复现值 zone / zonation_6g」。
# 运行：Rscript --vanilla 03_snrna_prkce_norms.R [outdir]
suppressPackageStartupMessages({library(data.table); library(edgeR)})

args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
up_root <- if (is.na(script_file)) "." else dirname(dirname(dirname(normalizePath(script_file))))
outdir <- if (length(args) >= 1) args[1] else file.path(up_root, "out", "M8_Comms")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
snrna_dir <- file.path(up_root, "out", "M8_Comms_snrna")
m6_dir <- file.path(up_root, "out", "M6_singlecell")
try_filter <- Sys.getenv("TRY_FILTER", "1") == "1"

partial_spearman <- function(x, y, Z) {
  rx <- rank(x); ry <- rank(y)
  if (!is.null(Z)) { rx <- resid(lm(rx ~ Z)); ry <- resid(lm(ry ~ Z)) }
  r <- cor(rx, ry); n <- length(x)
  k <- if (is.null(Z)) 0 else ncol(Z) - 1
  df <- n - 2 - k
  tstat <- r * sqrt(df / (1 - r^2)); p <- 2 * pt(-abs(tstat), df)
  z <- atanh(r); se <- 1 / sqrt(n - 3 - k)
  lo <- tanh(z - qnorm(0.975) * se); hi <- tanh(z + qnorm(0.975) * se)
  c(n = n, df_resid = df, r = r, ci_low = lo, ci_high = hi, p = p)
}

ols_hc3 <- function(x, y, Z) {
  X <- cbind(1, x, if (is.null(Z)) NULL else Z[, -1, drop = FALSE])
  fit <- lm.fit(X, y); e <- fit$residuals; n <- nrow(X); k <- ncol(X)
  XtXi <- solve(crossprod(X))
  h <- rowSums((X %*% XtXi) * X)
  meat <- crossprod(X * (e^2 / (1 - h)^2), X)
  V <- XtXi %*% meat %*% XtXi
  b <- unname(fit$coefficients[2]); se <- sqrt(V[2, 2])
  c(ols_hc3_beta = b, ols_hc3_se = se,
    ols_hc3_beta_std = b * sd(x) / sd(y),
    ols_hc3_p = 2 * pt(-abs(b / se), n - k))
}

# ---------------- GSE289173 ----------------
pb28 <- readRDS(file.path(snrna_dir, "pseudobulk_counts_gse289173_qc_main.rds"))
cov28 <- fread(file.path(m6_dir, "gse289173_donor_covariates_qc36321.tsv"))
cov28 <- as.data.frame(cov28); stopifnot(all(cov28$sample %in% rownames(pb28)))
cov28 <- cov28[match(rownames(pb28), cov28$sample), ]
cov28$log10_median_UMI <- cov28$depth
cov28$zonation_6g <- cov28$zone
stopifnot(!anyNA(cov28$group), !anyNA(cov28$sex), !anyNA(cov28$log10_median_UMI))

# ---------------- GSE202379 ----------------
pb20 <- readRDS(file.path(snrna_dir, "pseudobulk_counts_gse202379_qc_main.rds"))
cov20 <- fread(file.path(m6_dir, "gse202379_donor_covariates_repro.tsv"))
cov20 <- as.data.frame(cov20); cov20$donor <- as.character(cov20$donor)
stopifnot(all(cov20$donor %in% rownames(pb20)))
cov20 <- cov20[match(rownames(pb20), as.character(cov20$donor)), ]
stopifnot(!anyNA(cov20$stage), !anyNA(cov20$sex), !anyNA(cov20$log10_median_UMI))

build_exprs <- function(pb, stage) {
  y <- DGEList(counts = pb)
  # rawCPM 用未过滤的全部基因（与归档 rawCPM 值一致）
  lib <- colSums(pb)
  out <- list(rawCPM = log2(t(t(pb) / lib) * 1e6 + 1))
  if (try_filter) {
    keep <- filterByExpr(y, group = factor(stage))
    cat("  filterByExpr kept:", sum(keep), "of", nrow(pb), "\n")
    y <- y[keep, , keep.lib.sizes = FALSE]
  }
  for (meth in c("TMM", "RLE", "upperquartile")) {
    yy <- calcNormFactors(y, method = meth)
    out[[meth]] <- cpm(yy, log = TRUE, prior.count = 1)
  }
  out
}

models <- list(
  list(model_id = "primary_full", cov = "stage + log10_median_UMI + sex + zonation_6g",
       f = "~ factor(d$stage) + d$log10_median_UMI + factor(d$sex) + d$zonation_6g"),
  list(model_id = "stage_umi", cov = "stage + log10_median_UMI",
       f = "~ factor(d$stage) + d$log10_median_UMI"),
  list(model_id = "crude", cov = "none", f = "~ 1")
)

rows <- list()
for (co in c("GSE289173", "GSE202379")) {
  # 02 保存的 pseudobulk 是 donors x genes，这里转成 edgeR 需要的 genes x donors
  pb <- t(if (co == "GSE289173") pb28 else pb20)
  d <- if (co == "GSE289173") transform(cov28, stage = group) else transform(cov20, stage = stage)
  cat(co, "pb", paste(dim(pb), collapse = " x "), "\n")
  if (!("MGLL" %in% rownames(pb)) || !("PRKCE" %in% rownames(pb))) stop("MGLL/PRKCE missing")
  ex <- build_exprs(pb, d$stage)
  for (meth in c("TMM", "RLE", "upperquartile", "rawCPM")) {
    x <- ex[[meth]]["MGLL", ]; yv <- ex[[meth]]["PRKCE", ]
    for (mm in models) {
      Z <- if (mm$f == "~ 1") NULL else model.matrix(as.formula(mm$f), data = data.frame(dummy = 1))
      st <- partial_spearman(x, yv, Z)
      hc <- ols_hc3(x, yv, Z)
      rows[[length(rows) + 1]] <- data.frame(
        cohort = co, dataset = "QC_main", norm_method = meth, model_id = mm$model_id,
        covariates = mm$cov, n_donors = unname(st["n"]), spearman_r = unname(st["r"]),
        ci_low = unname(st["ci_low"]), ci_high = unname(st["ci_high"]),
        spearman_p = unname(st["p"]), df_resid = unname(st["df_resid"]),
        ols_hc3_beta = unname(hc["ols_hc3_beta"]), ols_hc3_se = unname(hc["ols_hc3_se"]),
        ols_hc3_beta_std = unname(hc["ols_hc3_beta_std"]), ols_hc3_p = unname(hc["ols_hc3_p"]),
        stringsAsFactors = FALSE)
    }
  }
  cat("  done", co, "\n")
}
out <- do.call(rbind, rows)
suffix <- if (try_filter) "_filterByExpr" else ""
fn <- file.path(outdir, paste0("M8_snrna_prkce_norms", suffix, ".tsv"))
write.table(out, fn, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", fn, nrow(out), "rows\n")
print(out[out$model_id == "crude", c("cohort", "norm_method", "spearman_r", "spearman_p")])
