#!/usr/bin/env Rscript
# 06_covariates_qc36321.R
# Reproduce the dcy Fig6F donor covariate table on the 36,321-nucleus QC hepatocyte subset.
# QC rule (dcy 01_precheck_all_four.R): total hepatocyte UMI > 1000, then boxplot.stats() outliers removed.
# Output: <out_dir>/gse289173_donor_covariates_qc36321.tsv
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "out"
cat("out_dir:", out_dir, "\n")
zon6 <- c("ASS1", "ALB", "PCK1", "GLUL", "CYP2E1", "CYP3A4")
obj <- readRDS(file.path(out_dir, "gse289173_annotated.rds"))
cat("loaded object:", paste(dim(obj), collapse = " x "), "\n")
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
tot <- fread(file.path(out_dir, "gse289173_cell_total_umi_raw.tsv.gz"))
md <- data.table(cell = colnames(obj), sample = obj$sample, group = obj$group,
                 sex = obj$sex, celltype = obj$celltype)
md[, lib := tot$total_umi_raw[match(cell, tot$cell)]]
stopifnot(!anyNA(md$lib))
hep <- md[celltype == "Hepatocyte"]
cat("hepatocyte nuclei:", nrow(hep), "\n")
stopifnot(nrow(hep) == 38446L)
gt <- hep[lib > 1000]
out_vals <- boxplot.stats(gt$lib)$out
hep[, keep := lib > 1000 & !(lib %in% out_vals)]
cat("after >1000:", nrow(gt), " after boxplot.stats:", sum(hep$keep), "\n")
stopifnot(sum(hep$keep) == 36321L)
cells <- hep$cell[hep$keep]
libc <- as.numeric(hep$lib[hep$keep])
stopifnot(all(zon6 %in% rownames(cnt)), "MGLL" %in% rownames(cnt))
sub <- as.matrix(cnt[zon6, cells, drop = FALSE])
norm <- log1p(t(t(sub) / pmax(libc, 1)) * 1e4)
z <- t(scale(t(norm)))  # 6 x n
zone <- colMeans(z[1:3, , drop = FALSE]) - colMeans(z[4:6, , drop = FALSE])
mgll <- as.numeric(cnt["MGLL", cells])
norm_mgll <- log1p(mgll / pmax(libc, 1) * 1e4)
dt <- hep[keep == TRUE]
dt[, zone_cell := zone]
dt[, mgll_count := mgll]
dt[, mgll_log1p := norm_mgll]
dt[, depth_cell := log10(pmax(lib, 1))]
don <- dt[, .(n_hep = .N, zone = mean(zone_cell), depth = log10(as.numeric(median(lib))),
              detection = mean(mgll_count > 0),
              positive = mean(mgll_log1p[mgll_count > 0]),
              mean_umi = mean(mgll_count), mean_log1p_cp10k = mean(mgll_log1p),
              median_umi = as.numeric(median(lib))),
          by = .(sample, group, sex)]
setorder(don, sample)
# donor-pseudobulk zonal score (z each zon6 gene across 48 donors on log2(1+CPM) pseudobulk)
pb <- rowsum(t(sub), group = dt$sample)  # donors x 6
pb_lib <- dt[, .(lib = sum(lib)), by = sample]
pb_log2cpm <- log2(1 + t(t(pb) / pb_lib$lib[match(rownames(pb), pb_lib$sample)]) * 1e6)
zpb <- t(scale(t(pb_log2cpm)))
zone_pb <- rowMeans(zpb[, 1:3, drop = FALSE]) - rowMeans(zpb[, 4:6, drop = FALSE])
don[, zone_pb := as.numeric(zone_pb[match(sample, rownames(pb))])]
cat("donors:", nrow(don), "\n")
print(head(don, 5))
fwrite(don, file.path(out_dir, "gse289173_donor_covariates_qc36321.tsv"), sep = "\t")
cat("DONE\n")
