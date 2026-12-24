#!/usr/bin/env Rscript
# M8-1 / FS14A：bulk 三个队列 MGLL vs PRKCE 的归一化敏感性（偏 Spearman）
# 输入：dcy_supplement_20261215/03_Fig6F_screen/{raw_bulk,per_donor} 下的原始计数与样本元数据
# 输出：--outdir 下的 M8_bulk_prkce_norms.tsv（11 个模型规格 × 4 种归一化，3 队列）
# 归一化：edgeR filterByExpr → TMM / RLE / upperquartile（cpm log=TRUE prior.count=1）；rawCPM=log2(CPM+1)（未过滤计数）
# 偏 Spearman：x,y 取秩后对协变量设计矩阵残差化，残差 Pearson r；df=n-2-k（k=设计矩阵列数-1）；
#              CI 用 Fisher z ± qnorm(.975)/sqrt(n-3-k)；p 用 t 分布。
suppressPackageStartupMessages({library(data.table); library(edgeR)})

args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
up_root <- if (is.na(script_file)) "." else dirname(dirname(dirname(normalizePath(script_file))))
outdir <- if (length(args) >= 1) args[1] else file.path(up_root, "out", "M8_Comms")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
suppressWarnings(suppressMessages(library(data.table)))
# 输入随包放在 upstream_repro_20261223/data/M8_Comms/bulk（原样拷贝自 hpc_full_pack...03_Fig6F_screen）
base_dir <- Sys.getenv("MASLD_BULK_BASE", file.path(up_root, "data", "M8_Comms", "bulk"))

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

read_counts <- function(cohort) {
  if (cohort == "GSE162694") {
    cnt <- fread(file.path(base_dir, "raw_bulk/GSE162694_raw_counts.csv.gz"), data.table = FALSE)
    rownames(cnt) <- cnt[[1]]; cnt[[1]] <- NULL
    m <- fread(file.path(base_dir, "per_donor/GSE162694_sample_metadata.tsv"), data.table = FALSE)
    cnt <- as.matrix(cnt[, m$sample_col, drop = FALSE])
    list(cnt = cnt, m = m)
  } else if (cohort == "GSE126848") {
    cnt <- read.delim(gzfile(file.path(base_dir, "raw_bulk/GSE126848_Gene_counts_raw.txt.gz")), check.names = FALSE)
    rownames(cnt) <- cnt[[1]]; cnt[[1]] <- NULL
    m <- fread(file.path(base_dir, "per_donor/GSE126848_sample_metadata.tsv"), data.table = FALSE)
    samp <- formatC(as.integer(m$sample_col), width = 4, flag = "0")
    stopifnot(all(samp %in% colnames(cnt)))
    cnt <- as.matrix(cnt[, samp, drop = FALSE])
    list(cnt = cnt, m = m)
  } else if (cohort == "GSE130970") {
    cnt <- fread(file.path(base_dir, "raw_bulk/GSE130970_all_sample_salmon_tximport_counts_entrez_gene_ID.csv.gz"), data.table = FALSE)
    rownames(cnt) <- as.character(cnt[[1]]); cnt[[1]] <- NULL
    m <- fread(file.path(base_dir, "per_donor/GSE130970_sample_metadata.tsv"), data.table = FALSE)
    cnt <- as.matrix(cnt[, m$sample_col, drop = FALSE])
    list(cnt = cnt, m = m)
  }
}

# model specs: list(cohort, model_id, covariates_formula (string in terms of m columns), subset expr)
specs <- list(
  list(cohort = "GSE162694", model_id = "primary_stage", cov = "fibrosis_stage (6-level)",
       f = "~ factor(m$fibrosis_stage)", sub = "rep(TRUE, nrow(m))"),
  list(cohort = "GSE162694", model_id = "adj_stage_age_sex", cov = "fibrosis_stage + age + sex",
       f = "~ factor(m$fibrosis_stage) + m$age + factor(m$Sex)", sub = "rep(TRUE, nrow(m))"),
  list(cohort = "GSE162694", model_id = "adj_stage_age_sex_nas", cov = "fibrosis_stage + age + sex + NAS",
       f = "~ factor(m$fibrosis_stage) + m$age + factor(m$Sex) + m$nas_score",
       sub = "!is.na(m$nas_score) & !is.na(m$age) & !is.na(m$Sex)"),
  list(cohort = "GSE162694", model_id = "crude", cov = "none", f = "~ 1", sub = "rep(TRUE, nrow(m))"),
  list(cohort = "GSE126848", model_id = "primary_stage", cov = "disease_group (4-level)",
       f = "~ factor(m$group_vec)", sub = "rep(TRUE, nrow(m))"),
  list(cohort = "GSE126848", model_id = "adj_stage_sex", cov = "disease_group + sex",
       f = "~ factor(m$group_vec) + factor(m$gender)", sub = "rep(TRUE, nrow(m))"),
  list(cohort = "GSE126848", model_id = "crude", cov = "none", f = "~ 1", sub = "rep(TRUE, nrow(m))"),
  list(cohort = "GSE130970", model_id = "primary_stage", cov = "NAS_3level + fibrosis_stage",
       f = "~ factor(m$group_vec) + factor(m$fibrosis_stage)", sub = "rep(TRUE, nrow(m))"),
  list(cohort = "GSE130970", model_id = "adj_stage_age_sex", cov = "NAS_3level + fibrosis_stage + age + sex",
       f = "~ factor(m$group_vec) + factor(m$fibrosis_stage) + m$age_at_biopsy + factor(m$Sex)",
       sub = "!is.na(m$age_at_biopsy) & !is.na(m$Sex)"),
  list(cohort = "GSE130970", model_id = "adj_nas_cont_fib_age_sex", cov = "NAS_cont + fibrosis_stage + age + sex",
       f = "~ m$nafld_activity_score + factor(m$fibrosis_stage) + m$age_at_biopsy + factor(m$Sex)",
       sub = "!is.na(m$age_at_biopsy) & !is.na(m$Sex)"),
  list(cohort = "GSE130970", model_id = "crude", cov = "none", f = "~ 1", sub = "rep(TRUE, nrow(m))")
)

genes <- list(GSE162694 = c("ENSG00000074416", "ENSG00000171132"),
              GSE126848 = c("ENSG00000074416", "ENSG00000171132"),
              GSE130970 = c("11343", "5581"))
cache <- list()
rows <- list()

for (sp in specs) {
  co <- sp$cohort
  if (is.null(cache[[co]])) {
    d <- read_counts(co); m <- d$m; cnt <- d$cnt
    y <- DGEList(counts = cnt); y <- y[filterByExpr(y, group = m$group_vec), , keep.lib.sizes = FALSE]
    lib <- colSums(cnt)
    exprs <- list(rawCPM = log2(t(t(cnt) / lib) * 1e6 + 1))
    for (meth in c("TMM", "RLE", "upperquartile")) {
      yy <- calcNormFactors(y, method = meth); exprs[[meth]] <- cpm(yy, log = TRUE, prior.count = 1)
    }
    cache[[co]] <- list(m = m, exprs = exprs, genes = genes[[co]], kept = nrow(y))
    cat(co, "kept genes:", nrow(y), "\n")
  }
  ce <- cache[[co]]; m <- ce$m
  keep <- eval(parse(text = sp$sub))
  mg <- ce$genes[1]; pr <- ce$genes[2]
  m <- ce$m[keep, , drop = FALSE]
  for (meth in c("TMM", "RLE", "upperquartile", "rawCPM")) {
    ex <- ce$exprs[[meth]]
    x <- ex[mg, keep]; yv <- ex[pr, keep]
    Z <- if (sp$f == "~ 1") NULL else model.matrix(as.formula(sp$f))
    st <- partial_spearman(x, yv, Z)
    rows[[length(rows) + 1]] <- data.frame(cohort = co, norm_method = meth, model_id = sp$model_id,
      covariates = sp$cov, n = unname(st["n"]), spearman_r = unname(st["r"]),
      ci_low = unname(st["ci_low"]), ci_high = unname(st["ci_high"]), spearman_p = unname(st["p"]),
      df_resid = unname(st["df_resid"]), stringsAsFactors = FALSE)
  }
}

out <- do.call(rbind, rows)
write.table(out, file.path(outdir, "M8_bulk_prkce_norms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", file.path(outdir, "M8_bulk_prkce_norms.tsv"), nrow(out), "rows\n")
