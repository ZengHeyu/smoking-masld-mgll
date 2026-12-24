# 02_gse289173_annotate_export.R
# 目的：对 01 产出的 GSE289173 对象做 cluster 水平 marker 检出率 z 分数自动注释，
#       并导出 Fig5 定位、供体配对所需的细胞元数据与聚合表。
# 输入：out/gse289173_qc_integrate.rds（106,022 核，27 簇）
# 输出：
#   out/gse289173_annotated.rds                    (含 celltype 的 Seurat 对象，供后续伪批量)
#   out/gse289173_cluster_call.tsv                 (簇 → celltype 注释)
#   out/gse289173_cluster_scores.tsv               (簇 × 12 类 marker 得分)
#   out/gse289173_cell_meta.tsv.gz                 (cell, sample, group, sex, celltype, UMAP, 3 基因检出 0/1)
#   out/tables/Fig5A_three_gene_localization.tsv   (12 类 × 3 基因 定位表，对齐 Batch2 冻结表列结构)
#   out/tables/Fig5_donor_celltype_3gene_detection.tsv (donor × celltype × gene 检出率)
# 环境：R 4.5.1, Seurat/Matrix/data.table；预计 3–6 分钟（读取 + 保存大对象占大头）
# 注释规则与 W\Rwork\repro\v2\05_perturb\scripts\F5_annotate_export.R 相同；无 override 文件。

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
})
args <- commandArgs(FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
script <- normalizePath(script)
root <- Sys.getenv("MASLD_M6_ROOT", unset = dirname(dirname(dirname(script))))
out_dir <- Sys.getenv("MASLD_M6_OUT", unset = file.path(root, "out", "M6_singlecell"))
tab_dir <- file.path(out_dir, "tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()

obj <- readRDS(file.path(out_dir, "gse289173_qc_integrate.rds"))
cat("loaded:", paste(dim(obj), collapse = " x "), " clusters:", uniqueN(obj$seurat_clusters), "\n")

# --- marker 集（与 F5_annotate_export.R 完全相同）---
sets <- list(
  Hepatocyte    = c("ALB","APOA1","HP","TTR","TF","SERPINA1","CYP2E1"),
  Cholangiocyte = c("KRT19","KRT7","SOX9","EPCAM"),
  Endothelial   = c("PECAM1","VWF","KDR","ENG","CLEC4G"),
  Stellate      = c("COL1A1","COL1A2","ACTA2","RGS5","PDGFRB"),
  Macrophage    = c("CD68","C1QA","C1QB","MRC1","MARCO","CD163"),
  Monocyte      = c("CD14","FCN1","S100A8","S100A9","VCAN"),
  Tcell         = c("CD3D","CD3E","IL7R","CD2","TRAC"),
  NK            = c("NKG7","GNLY","KLRD1","NCAM1","KLRF1"),
  Bcell         = c("MS4A1","CD79A","CD19","CD37"),
  Plasma        = c("MZB1","JCHAIN","IGHG1","DERL3"),
  Neutrophil    = c("FCGR3B","CXCR2","CSF3R","S100A12"),
  Mast          = c("TPSAB1","CPA3","KIT","MS4A2")
)
sets <- lapply(sets, function(g) intersect(g, rownames(obj)))
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
cl <- as.character(obj$seurat_clusters); cls <- sort(unique(cl))
genes <- unique(unlist(sets))
det <- sapply(cls, function(k) Matrix::rowMeans(cnt[genes, cl == k, drop = FALSE] > 0))
score <- sapply(sets, function(g) colMeans(det[g, , drop = FALSE]))
z <- scale(score)
call <- data.table(cluster = cls, n = as.integer(table(cl)[cls]),
                   best = colnames(z)[apply(z, 1, which.max)],
                   top_z = round(apply(z, 1, max), 2))
fwrite(data.table(cluster = cls, as.data.frame(round(score, 3))),
       file.path(out_dir, "gse289173_cluster_scores.tsv"), sep = "\t")
fwrite(call, file.path(out_dir, "gse289173_cluster_call.tsv"), sep = "\t")
print(call)
map <- setNames(call$best, call$cluster)
obj$celltype <- unname(map[cl])
cat("celltype counts:\n"); print(table(obj$celltype))
stopifnot(ncol(obj) == 106022L, uniqueN(obj$celltype) == 12L,
          as.integer(table(obj$celltype)[["Hepatocyte"]]) == 38446L)

# --- 3 基因检出 ---
gs3 <- c("MGLL", "USP30", "CHRNB1")
stopifnot(all(gs3 %in% rownames(obj)))
det3 <- as.matrix(cnt[gs3, , drop = FALSE] > 0)
lib <- Matrix::colSums(cnt)
md <- data.table(cell = colnames(obj), sample = obj$sample, group = obj$group,
                 sex = obj$sex, celltype = obj$celltype,
                 UMAP_1 = Embeddings(obj, "umap")[, 1],
                 UMAP_2 = Embeddings(obj, "umap")[, 2])
md <- cbind(md, as.data.table(t(det3 * 1L)))
fwrite(md, file.path(out_dir, "gse289173_cell_meta.tsv.gz"), sep = "\t")

# --- 12 类 × 3 基因定位表（列结构对齐 Batch2_GSE289173_3基因_12类细胞定位表.tsv）---
loc <- list()
for (g in gs3) {
  x <- as.numeric(cnt[g, ]); d <- det3[g, ]
  overall_pct <- 100 * mean(d)
  tmp <- md[, .(total_nuclei = .N,
                detected_nuclei = sum(d[.I]),
                total_donors = uniqueN(sample),
                detected_donors = uniqueN(sample[d[.I] == 1]),
                mean_umi = mean(x[.I]),
                mean_log1p_cp10k = mean(log1p(x[.I] / lib[.I] * 1e4))),
            by = celltype]
  tmp[, gene := g]
  tmp[, detection_pct := 100 * detected_nuclei / total_nuclei]
  tmp[, overall_detection_pct := overall_pct]
  tmp[, enrichment_vs_overall := detection_pct / overall_pct]
  tmp[, scaled_mean_expr_z := as.numeric(scale(mean_log1p_cp10k))]
  tmp[, scaled_mean_expr_01 := (mean_log1p_cp10k - min(mean_log1p_cp10k)) /
                                 (max(mean_log1p_cp10k) - min(mean_log1p_cp10k))]
  loc[[g]] <- tmp
}
loc <- rbindlist(loc)
setcolorder(loc, c("gene","celltype","total_nuclei","detected_nuclei","detection_pct",
                   "total_donors","detected_donors","mean_umi","mean_log1p_cp10k",
                   "overall_detection_pct","enrichment_vs_overall",
                   "scaled_mean_expr_z","scaled_mean_expr_01"))
setorder(loc, gene, celltype)
fwrite(loc, file.path(tab_dir, "Fig5A_three_gene_localization.tsv"), sep = "\t")
print(loc)

# --- donor × celltype × gene 检出率（Fig5D/E 输入）---
pair <- list()
for (g in gs3) {
  d <- det3[g, ]
  tmp <- md[, .(n_nuclei = .N, detected_nuclei = sum(d[.I])),
            by = .(donor = sample, group, celltype)]
  tmp[, gene := g]
  tmp[, detection_pct := 100 * detected_nuclei / n_nuclei]
  pair[[g]] <- tmp
}
pair <- rbindlist(pair)
setcolorder(pair, c("donor","group","celltype","gene","n_nuclei","detected_nuclei","detection_pct"))
setorder(pair, gene, donor, celltype)
fwrite(pair, file.path(tab_dir, "Fig5_donor_celltype_3gene_detection.tsv"), sep = "\t")

# --- 供体 × 细胞类型 汇总（总核数），用于核对 12 类分布 ---
ct <- md[, .(n_nuclei = .N), by = .(donor = sample, group, celltype)]
fwrite(ct, file.path(tab_dir, "GSE289173_donor_celltype_n.tsv"), sep = "\t")

saveRDS(obj, file.path(out_dir, "gse289173_annotated.rds"))
cat("donor-celltype rows:", nrow(pair), " localization rows:", nrow(loc), "\n")
cat(sprintf("DONE 02 in %.1f min\n", as.numeric(as.difftime(Sys.time() - t0, units = "mins"))))
