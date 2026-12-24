# 03_aggregate_pairing_stage.R
# 目的：从注释后的 GSE289173 对象产出 dcy 冻结表的等价物：
#   (a) 供体 × 细胞类型 × 基因聚合（4 基因）；
#   (b) Fig5C 分期 × 细胞类型矩阵 + 分期供体数；
#   (c) 肝细胞 10 基因（MGLL + 9 筛查基因）供体级伪批量 + Fig6F 协变量；
#   (d) 供体配对检验（Hodges-Lehmann + Wilcoxon 符号秩，与冻结口径一致：
#       R wilcox.test(diff, exact=FALSE, correct=TRUE, conf.int=TRUE)）。
# 输入：out/gse289173_annotated.rds
# 输出：
#   out/gse289173_donor_celltype_aggregates.tsv.gz
#   out/tables/Fig5C_stage_celltype_matrix.tsv
#   out/tables/GSE289173_stage_donor_counts.tsv
#   out/gse289173_hepatocyte_pseudobulk_10gene.tsv
#   out/gse289173_donor_covariates.tsv
#   out/tables/Fig5_paired_threshold_verification.tsv
# 环境：R 4.5.1, Seurat/Matrix/data.table；预计 4–8 分钟

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
})
args <- commandArgs(FALSE)
script <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]))
root <- Sys.getenv("MASLD_M6_ROOT", unset = dirname(dirname(dirname(script))))
out_dir <- Sys.getenv("MASLD_M6_OUT", unset = file.path(root, "out", "M6_singlecell")); tab_dir <- file.path(out_dir, "tables")
t0 <- Sys.time()

obj <- readRDS(file.path(out_dir, "gse289173_annotated.rds"))
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
meta <- as.data.table(obj[[]], keep.rownames = "cell")
# lib 用「基因过滤前的全基因 raw total UMI」（与 dcy 冻结表 total_umi 口径一致；
# Seurat 对象 counts 层已滤走 min.cells<3 的 4,165 个基因，直接 colSums 会略小 ~2e-4）
tot_raw <- fread(file.path(out_dir, "gse289173_cell_total_umi_raw.tsv.gz"))
meta[, lib := tot_raw$total_umi_raw[match(cell, tot_raw$cell)]]
if (anyNA(meta$lib)) stop("raw total UMI missing for some cells (run 00_raw_total_umi.py first)")
meta[, celltype := as.character(celltype)]
meta[, sample := as.character(sample)]
meta[, group := as.character(group)]
meta[, sex := as.character(sex)]
cat("cells:", nrow(meta), " celltypes:", uniqueN(meta$celltype), "\n")

metric_genes <- c("MGLL", "PRKCE", "USP30", "CHRNB1")
screen9 <- c("PRKCE", "ACLY", "PNPLA3", "PC", "FADS2", "PLCG1", "FADS1", "IGF1", "IGFBP2")
hep_genes <- c("MGLL", screen9)
needed <- unique(c(metric_genes, hep_genes))
stopifnot(all(needed %in% rownames(cnt)))
sub <- cnt[needed, , drop = FALSE]

# --- (a) donor × celltype aggregation ---
det <- as.matrix(sub) > 0
lib <- meta$lib
logm <- log1p(sweep(as.matrix(sub[metric_genes, , drop = FALSE]), 2,
                     pmax(lib, 1), "/") * 1e4)
rownames(logm) <- metric_genes
ct <- meta$celltype; donor <- meta$sample
key <- paste(donor, ct, sep = "\r")
agg <- rbindlist(lapply(split(seq_len(nrow(meta)), key), function(j) {
  row <- data.table(donor = donor[j[1]], stage = meta$group[j[1]], celltype = ct[j[1]],
                    n_cells = length(j), total_umi = sum(lib[j]))
  for (g in metric_genes) {
    row[, (paste0(g, "_umi")) := as.numeric(sum(sub[g, j]))]
    row[, (paste0(g, "_det")) := as.numeric(sum(det[g, j]))]
    row[, (paste0(g, "_sum_log1p_cp10k")) := as.numeric(sum(logm[g, j]))]
  }
  row
}))
setorder(agg, donor, celltype)
cat("donor-celltype rows:", nrow(agg), " total cells:", sum(agg$n_cells), "\n")
stopifnot(sum(agg$n_cells) == 106022L)
fwrite(agg, file.path(out_dir, "gse289173_donor_celltype_aggregates.tsv.gz"), sep = "\t")

# --- (b) Fig5C stage × celltype pooled matrix ---
fig5c_long <- agg[, .(
  n_cells = sum(n_cells), n_donors = uniqueN(donor),
  MGLL_det = sum(MGLL_det), USP30_det = sum(USP30_det), CHRNB1_det = sum(CHRNB1_det),
  MGLL_sum_log1p_cp10k = sum(MGLL_sum_log1p_cp10k),
  USP30_sum_log1p_cp10k = sum(USP30_sum_log1p_cp10k),
  CHRNB1_sum_log1p_cp10k = sum(CHRNB1_sum_log1p_cp10k)
), by = .(stage, celltype)]
fig5c <- rbindlist(lapply(c("MGLL", "USP30", "CHRNB1"), function(g) data.table(
  stage = fig5c_long$stage, celltype = fig5c_long$celltype, gene = g,
  n_cells = fig5c_long$n_cells, n_donors = fig5c_long$n_donors,
  detection_rate = fig5c_long[[paste0(g, "_det")]] / fig5c_long$n_cells,
  mean_log1p_cp10k = fig5c_long[[paste0(g, "_sum_log1p_cp10k")]] / fig5c_long$n_cells
)))
fig5c[, scaled_mean := mean_log1p_cp10k / max(mean_log1p_cp10k), by = gene]
setorder(fig5c, gene, stage, celltype)
fwrite(fig5c, file.path(tab_dir, "Fig5C_stage_celltype_matrix.tsv"), sep = "\t")

stage_counts <- unique(meta[, .(donor = sample, stage = group)])[, .(n_donors = .N), by = stage]
fwrite(stage_counts, file.path(tab_dir, "GSE289173_stage_donor_counts.tsv"), sep = "\t")
print(stage_counts)

# --- (c) hepatocyte pseudobulk 10 genes + covariates ---
jh <- which(ct == "Hepatocyte")
stopifnot(length(jh) == 38446L)
hep <- meta[jh, .(donor = sample, stage = group, sex = sex, total_umi = lib)]
hep <- hep[, .(n_hep = .N, total_umi_hep = sum(total_umi)), by = .(donor, stage, sex)]
# per-gene sum (in a single pass over unique donors)
for (g in hep_genes) {
  s <- tapply(as.numeric(sub[g, jh]), meta$sample[jh], sum)
  hep[, (paste0(g, "_umi")) := as.numeric(s[donor])]
}
for (g in hep_genes) {
  hep[, (paste0(g, "_log2cpm")) := log2(1 + get(paste0(g, "_umi")) / pmax(total_umi_hep, 1) * 1e6)]
}
# covariates: depth=log10(median lib), detection=MGLL detection fraction
depth <- meta[jh, .(log10_median_UMI = log10(median(lib))), by = .(donor = sample)]
mgll_det_vec <- as.numeric(sub["MGLL", ] > 0)
mdet <- data.table(donor = meta$sample[jh], det = mgll_det_vec[jh])[
  , .(detection = mean(det)), by = donor]
# zonation_6g: log1p(CP10K) z-scored across hepatocytes, pp - pc
z6 <- c("ASS1", "ALB", "PCK1", "GLUL", "CYP2E1", "CYP3A4")
stopifnot(all(z6 %in% rownames(cnt)))
zm <- log1p(sweep(as.matrix(cnt[z6, jh, drop = FALSE]), 2, pmax(lib[jh], 1), "/") * 1e4)
zrow <- t(scale(t(zm)))   # scale each gene across hepatocytes
zone_cell <- colMeans(zrow[z6[1:3], , drop = FALSE]) - colMeans(zrow[z6[4:6], , drop = FALSE])
zone_donor <- data.table(donor = meta$sample[jh], zone = as.numeric(zone_cell))[
  , .(zonation_6g = mean(zone)), by = donor]
hep <- merge(hep, depth, by = "donor")
hep <- merge(hep, mdet, by = "donor")
hep <- merge(hep, zone_donor, by = "donor")
hep[, positive := MGLL_log2cpm]
setcolorder(hep, c("donor","stage","n_hep","total_umi_hep",
                   paste0(hep_genes, "_umi"), paste0(hep_genes, "_log2cpm"),
                   "sex","zonation_6g","log10_median_UMI","detection","positive"))
setorder(hep, donor)
cat("hep pseudobulk donors:", nrow(hep), " n_hep total:", sum(hep$n_hep), "\n")
stopifnot(nrow(hep) == 48L)
fwrite(hep, file.path(out_dir, "gse289173_hepatocyte_pseudobulk_10gene.tsv"), sep = "\t")

# Fig6F 协变量表（stage, sex, zone, depth, detection, positive）
cov <- hep[, .(stage, sex, zone = zonation_6g, depth = log10_median_UMI,
               detection, positive)]
fwrite(cov, file.path(out_dir, "gse289173_donor_covariates.tsv"), sep = "\t")

# --- (d) donor-paired detection test (Fig5D/E) ---
det3 <- as.matrix(sub[c("MGLL","USP30","CHRNB1"), , drop = FALSE]) > 0
pd <- rbindlist(lapply(c("MGLL","USP30","CHRNB1"), function(g) {
  data.table(donor = meta$sample, group = meta$group, celltype = meta$celltype,
             gene = g, detect = as.integer(det3[g, ]))
}))
pd <- pd[, .(n_nuclei = .N, detected_nuclei = sum(detect)), by = .(donor, group, celltype, gene)]
pd[, detection_pct := 100 * detected_nuclei / n_nuclei]
pair_out <- list()
for (partner in c("Cholangiocyte","Macrophage","Monocyte","Neutrophil")) {
  for (mn in c(10L, 20L)) {
    for (g in c("MGLL","USP30","CHRNB1")) {
      h <- pd[celltype == "Hepatocyte" & gene == g & n_nuclei >= mn, .(donor, hp = detection_pct)]
      p <- pd[celltype == partner & gene == g & n_nuclei >= mn, .(donor, pp = detection_pct)]
      m <- merge(h, p, by = "donor"); dd <- m$hp - m$pp
      r <- suppressWarnings(wilcox.test(dd, conf.int = TRUE, exact = FALSE, correct = TRUE))
      pair_out[[length(pair_out) + 1L]] <- data.table(
        partner = partner, min_nuclei = mn, gene = g, n_donors = nrow(m),
        hl_diff_pp = unname(r$estimate), wilcox_p = r$p.value)
    }
  }
}
pair <- rbindlist(pair_out)
setorder(pair, partner, min_nuclei, gene)
fwrite(pair, file.path(tab_dir, "Fig5_paired_threshold_verification.tsv"), sep = "\t")
print(pair)

cat(sprintf("DONE 03 in %.1f min\n", as.numeric(as.difftime(Sys.time() - t0, units = "mins"))))
