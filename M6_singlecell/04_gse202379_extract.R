# 04_gse202379_extract.R
# 目的：从 GEO 官方 GSE202379 SeuratObject_AllCells.rds（99,809 核 / 47 供体）中
#       抽取元数据与 13 个目标基因计数，形成轻量 cache，并生成全队列供体×细胞类型聚合。
# 输入：<raw GEO>/GSE202379/GSE202379_SeuratObject_AllCells.rds (2.9 GB，官方对象)
# 输出：
#   out/gse202379_cell_cache.tsv.gz              (cell, donor, stage, celltype, total_umi, 13 genes)
#   out/gse202379_donor_celltype_aggregates.tsv.gz (47 供体，n_cells/total_umi/MGLL_umi/PRKCE_umi)
#   out/gse202379_meta_levels.tsv                 (stage × donor × celltype 计数核对)
#   logs 中打印 per-donor 肝细胞核数（供 05 建立 38 供体主分析 QC 用）
# 环境：R 4.5.1, Seurat/SeuratObject/Matrix/data.table；峰值内存约 8–12 GB；预计 8–20 分钟（读 RDS 为主）
# 说明：该 RDS 是 GEO 页面提供的原始补充对象（不是冻结聚合表），本脚本从中重新抽基因与细胞元数据。

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
})
args <- commandArgs(FALSE)
script <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]))
root <- Sys.getenv("MASLD_M6_ROOT", unset = dirname(dirname(dirname(script))))
rds <- Sys.getenv("MASLD_GSE202379_RDS", unset = file.path(root, "data", "M6_singlecell", "raw_geo", "GSE202379_SeuratObject_AllCells.rds"))
out_dir <- Sys.getenv("MASLD_M6_OUT", unset = file.path(root, "out", "M6_singlecell"))
t0 <- Sys.time()
cat("[start]", format(t0), " reading", basename(rds), "\n")

seu <- readRDS(rds)
cat("loaded object:", paste(dim(seu), collapse = " x "), "\n")
md <- as.data.table(seu@meta.data, keep.rownames = "cell")
need_md <- c("Patient.ID", "Disease.status", "cell.annotation")
stopifnot(all(need_md %in% names(md)))
cat("metadata columns:", paste(names(md), collapse = ", "), "\n")
cat("nuclei:", nrow(md), " donors:", uniqueN(md$Patient.ID), "\n")
print(table(md$Disease.status))
print(table(md$cell.annotation))

genes <- c("MGLL","PRKCE","USP30","CHRNB1",
           "ACLY","PNPLA3","PC","FADS2","PLCG1","FADS1","IGF1","IGFBP2")
cnt <- GetAssayData(seu, assay = "RNA", layer = "counts")
stopifnot(all(genes %in% rownames(cnt)))
lib <- as.numeric(Matrix::colSums(cnt))
sub <- cnt[genes, , drop = FALSE]
cat("subset genes:", nrow(sub), " cells:", ncol(sub), "\n")

cache <- data.table(cell = md$cell, donor = as.character(md$Patient.ID),
                    stage = as.character(md$Disease.status),
                    celltype = as.character(md$cell.annotation),
                    total_umi = lib)
for (g in genes) cache[, (g) := as.numeric(sub[g, ])]
fwrite(cache, file.path(out_dir, "gse202379_cell_cache.tsv.gz"), sep = "\t")
rm(seu, cnt, sub); gc(verbose = FALSE)

agg <- cache[, .(n_cells = .N, total_umi = sum(total_umi),
                 MGLL_umi = sum(MGLL), PRKCE_umi = sum(PRKCE)),
             by = .(donor, stage, celltype)]
setorder(agg, donor, celltype)
fwrite(agg, file.path(out_dir, "gse202379_donor_celltype_aggregates.tsv.gz"), sep = "\t")
cat("aggregate rows:", nrow(agg), " cells:", sum(agg$n_cells), "\n")

# per-donor hepatocyte nuclei counts (all 47) for QC reconstruction
hep <- cache[celltype == "Hepatocytes", .(n_hep = .N), by = .(donor, stage)]
setorder(hep, n_hep)
fwrite(hep, file.path(out_dir, "gse202379_per_donor_hepatocyte_n.tsv"), sep = "\t")
print(hep)
cat("total hepatocytes:", sum(hep$n_hep), "\n")
cat(sprintf("DONE 04 in %.1f min\n", as.numeric(as.difftime(Sys.time() - t0, units = "mins"))))
