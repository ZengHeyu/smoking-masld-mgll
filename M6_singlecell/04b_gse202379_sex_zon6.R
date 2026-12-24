#!/usr/bin/env Rscript
# 04b_gse202379_sex_zon6.R
# 目的：04 的 cache 未含供体性别与 zonation 六基因；本脚本从同一 GEO AllCells 对象补抽。
# 输入：MASLD_GSE202379_RDS（默认 <root>/data/M6_singlecell/raw_geo/GSE202379_SeuratObject_AllCells.rds）
# 输出：
#   out/M6_singlecell/gse202379_donor_sex.tsv         (donor, sex)
#   out/M6_singlecell/gse202379_hep_zon6_umi.tsv.gz   (cell, donor, ASS1, ALB, PCK1, GLUL, CYP2E1, CYP3A4)
# 环境：R 4.5.1 Seurat/SeuratObject/Matrix/data.table（与 04 相同，读 RDS ~1 分钟）
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
})
args <- commandArgs(FALSE)
script <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]))
root <- Sys.getenv("MASLD_M6_ROOT", unset = dirname(dirname(dirname(script))))
rds <- Sys.getenv("MASLD_GSE202379_RDS", unset = file.path(root, "data", "M6_singlecell", "raw_geo", "GSE202379_SeuratObject_AllCells.rds"))
out_dir <- Sys.getenv("MASLD_M6_OUT", unset = file.path(root, "out", "M6_singlecell"))
t0 <- Sys.time()

seu <- readRDS(rds)
md <- as.data.table(seu@meta.data, keep.rownames = "cell")
need_md <- c("Patient.ID", "Disease.status", "cell.annotation", "Gender")
stopifnot(all(need_md %in% names(md)))
md[, donor := as.character(Patient.ID)]

# donor-level sex: each donor should have a single value
sx <- unique(md[, .(donor, sex = as.character(Gender))])
if (anyDuplicated(sx$donor)) {
  sx <- sx[, .(sex = paste(sort(unique(sex)), collapse = "/")), by = donor]
  cat("WARN: donors with >1 sex value:\n"); print(sx[grepl("/", sex)])
}
fwrite(sx, file.path(out_dir, "gse202379_donor_sex.tsv"), sep = "\t")
cat("donors with sex:", nrow(sx), "\n"); print(table(sx$sex, useNA = "ifany"))

zon6 <- c("ASS1", "ALB", "PCK1", "GLUL", "CYP2E1", "CYP3A4")
cnt <- GetAssayData(seu, assay = "RNA", layer = "counts")
stopifnot(all(zon6 %in% rownames(cnt)))
cells <- md[cell.annotation == "Hepatocytes", cell]
cat("hepatocytes:", length(cells), "\n")
sub <- as.matrix(cnt[zon6, cells, drop = FALSE])
dt <- data.table(cell = cells, donor = md[match(cells, cell), donor])
for (g in zon6) dt[, (g) := as.numeric(sub[g, ])]
fwrite(dt, file.path(out_dir, "gse202379_hep_zon6_umi.tsv.gz"), sep = "\t")
cat("DONE 04b in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min\n")
cat("rows:", nrow(dt), "\n")
