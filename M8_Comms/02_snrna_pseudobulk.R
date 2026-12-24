#!/usr/bin/env Rscript
# 02_snrna_pseudobulk.R
# M8-1 / FS14A snRNA 部分：从 M6 的注释对象重建供体 × 全基因 pseudobulk 计数
#   GSE289173: QC_main 36,321 肝细胞 (out/M6_singlecell/gse289173_annotated.rds + work/gse289173_qc36321_cells.csv)
#   GSE202379: QC_main 40,892 肝细胞 (GSE202379_SeuratObject_AllCells.rds + out/M6_singlecell/gse202379_qc40892_cells.tsv.gz)
# 输出：<outdir>/pseudobulk_counts_<cohort>_qc_main.rds  (供体 × 基因 计数矩阵，整数)
# 运行：Rscript --vanilla 02_snrna_pseudobulk.R [outdir]
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(dirname(normalizePath(script_file))))
outdir <- if (length(args) >= 1) args[1] else file.path(root, "out", "M8_Comms_snrna")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
m6 <- file.path(root, "out", "M6_singlecell")
t0 <- Sys.time()
cat("[start]", format(t0), "\n")

# ---------------- GSE289173 ----------------
obj <- readRDS(file.path(m6, "gse289173_annotated.rds"))
cat("GSE289173 object:", paste(dim(obj), collapse = " x "), "\n")
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
q <- fread(file.path(root, "work", "gse289173_qc36321_cells.csv"))$cell
stopifnot(length(q) == 36321L, all(q %in% colnames(cnt)))
samp <- obj$sample[match(q, colnames(cnt))]
stopifnot(!anyNA(samp))
cat("GSE289173 QC cells:", length(q), " donors:", uniqueN(samp), " genes:", nrow(cnt), "\n")
groups <- split(q, samp)
pb28 <- do.call(rbind, lapply(groups, function(cc) Matrix::rowSums(cnt[, cc, drop = FALSE])))
rownames(pb28) <- names(groups)[order(names(groups))]
# reorder rows to sorted donor order matching do.call output
ord <- names(groups)
pb28 <- pb28
cat("pb28 dim:", paste(dim(pb28), collapse = " x "), " total counts:", sum(pb28), "\n")
cat("MGLL colsum:", sum(pb28[, "MGLL"]), " PRKCE:", sum(pb28[, "PRKCE"]), "\n")
saveRDS(pb28, file.path(outdir, "pseudobulk_counts_gse289173_qc_main.rds"))
rm(obj, cnt); gc(verbose = FALSE)
cat("GSE289173 done", format(Sys.time()), "\n")

# ---------------- GSE202379 ----------------
rds <- Sys.getenv("MASLD_GSE202379_RDS", unset = file.path(root, "data", "M6_singlecell", "raw_geo", "GSE202379_SeuratObject_AllCells.rds"))
obj2 <- readRDS(rds)
cat("GSE202379 object:", paste(dim(obj2), collapse = " x "), "\n")
cnt2 <- LayerData(obj2, assay = "RNA", layer = "counts")
q2 <- fread(file.path(m6, "gse202379_qc40892_cells.tsv.gz"))
stopifnot(nrow(q2) == 40892L, all(q2$cell %in% colnames(cnt2)))
don2 <- as.character(obj2$Patient.ID[match(q2$cell, colnames(cnt2))])
stopifnot(!anyNA(don2), as.character(q2$donor) == don2)
gr2 <- split(q2$cell, q2$donor)
pb20 <- do.call(rbind, lapply(gr2, function(cc) Matrix::rowSums(cnt2[, cc, drop = FALSE])))
rownames(pb20) <- names(gr2)
cat("pb20 dim:", paste(dim(pb20), collapse = " x "), " total counts:", sum(pb20), "\n")
cat("MGLL colsum:", sum(pb20[, "MGLL"]), " PRKCE:", sum(pb20[, "PRKCE"]), "\n")
saveRDS(pb20, file.path(outdir, "pseudobulk_counts_gse202379_qc_main.rds"))
cat("DONE", format(Sys.time()), "\n")
