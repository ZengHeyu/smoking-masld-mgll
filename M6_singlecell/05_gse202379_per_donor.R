#!/usr/bin/env Rscript
# 05_gse202379_per_donor.R
# 目的：从 04/04b 的 GEO AllCells 轻量缓存重建 dcy Fig6F/Fig6G 的 GSE202379 供体级表。
#   QC 级联（dcy Precheck1_QC_and_barcode_cascade.tsv，01_precheck_all_four.R）：
#     AllCells 99,809 (47 donors) → Hepatocytes 69,426 → 非肝硬化 38 donors 42,726
#     → total_umi > 1000: 42,689 → boxplot.stats() 上离群剔除: 40,892
# 输入（默认 <root>/out/M6_singlecell/）：
#   gse202379_cell_cache.tsv.gz (04), gse202379_hep_zon6_umi.tsv.gz + gse202379_donor_sex.tsv (04b)
# 输出：
#   gse202379_per_donor_Fig6F_repro.tsv       (38 供体：拟批量 10 基因 + QC 协变量)
#   gse202379_donor_covariates_repro.tsv      (38 供体协变量子集)
#   gse202379_qc40892_cells.tsv.gz            (最终 QC 细胞名单)
# 环境：R 4.5.1 data.table/Matrix
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(FALSE)
script <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]))
root <- Sys.getenv("MASLD_M6_ROOT", unset = dirname(dirname(dirname(script))))
out_dir <- Sys.getenv("MASLD_M6_OUT", unset = file.path(root, "out", "M6_singlecell"))
t0 <- Sys.time()

cache <- fread(file.path(out_dir, "gse202379_cell_cache.tsv.gz"))
zon6 <- c("ASS1", "ALB", "PCK1", "GLUL", "CYP2E1", "CYP3A4")
zon <- fread(file.path(out_dir, "gse202379_hep_zon6_umi.tsv.gz"))
sex <- fread(file.path(out_dir, "gse202379_donor_sex.tsv"))
screen9 <- c("PRKCE", "ACLY", "PNPLA3", "PC", "FADS2", "PLCG1", "FADS1", "IGF1", "IGFBP2")
hep_genes <- c("MGLL", screen9)

cat("cache rows:", nrow(cache), " donors:", uniqueN(cache$donor), "\n")
hep <- cache[celltype == "Hepatocytes"]
cat("hepatocytes:", nrow(hep), " donors:", uniqueN(hep$donor), "\n")
hep <- hep[stage %in% c("Healthy control", "NAFLD", "NASH w/o cirrhosis")]
cat("38 non-cirrhotic donors hepatocytes:", nrow(hep), " donors:", uniqueN(hep$donor), "\n")
stopifnot(nrow(hep) == 42726L, uniqueN(hep$donor) == 38L)

hep <- hep[total_umi > 1000]
cat("after >1000:", nrow(hep), "\n")
stopifnot(nrow(hep) == 42689L)
out_vals <- boxplot.stats(hep$total_umi)$out
hep <- hep[!(total_umi %in% out_vals)]
cat("after boxplot.stats:", nrow(hep), " donors:", uniqueN(hep$donor), "\n")
stopifnot(nrow(hep) == 40892L, uniqueN(hep$donor) == 38L)
fwrite(hep[, .(cell, donor, stage, total_umi)], file.path(out_dir, "gse202379_qc40892_cells.tsv.gz"), sep = "\t")

# ---- donor pseudobulk ----
pb <- hep[, c(list(n_hep = .N, total_umi_hep = sum(total_umi)),
              setNames(lapply(hep_genes, function(g) sum(get(g))), paste0(hep_genes, "_umi"))),
          by = .(donor, stage)]
for (g in hep_genes) pb[, (paste0(g, "_log2cpm")) := log2(1 + get(paste0(g, "_umi")) / pmax(total_umi_hep, 1) * 1e6)]

# ---- donor covariates ----
# sex
pb <- merge(pb, sex, by = "donor", all.x = TRUE)
stopifnot(!anyNA(pb$sex))
# depth / detection / positive（与 06 对 GSE289173 已核对一致的定义）
lib <- hep$total_umi
mgll <- hep$MGLL
norm_mgll <- log1p(mgll / pmax(lib, 1) * 1e4)
hep[, depth_cell := log10(pmax(total_umi, 1))]
hep[, mgll_pos := mgll > 0]
hep[, mgll_norm := norm_mgll]
extra <- hep[, .(log10_median_UMI = log10(as.numeric(median(total_umi))),
                 detection = mean(mgll_pos),
                 positive = mean(mgll_norm[mgll_pos])), by = donor]
pb <- merge(pb, extra, by = "donor", all.x = TRUE)

# zonation_6g（单细胞 6 基因 z 均值差；与 dcy 03_snrna compute_zonation_6g 同公式）
z <- merge(hep[, .(cell, donor, total_umi)], zon, by = c("cell", "donor"), all.x = TRUE)
stopifnot(!anyNA(z$ASS1))
sub <- t(as.matrix(z[, ..zon6]))  # 6 x n（与 GSE289173 的 06 同向）
libz <- z$total_umi
norm <- log1p(t(t(sub) / pmax(libz, 1)) * 1e4)
zz <- t(scale(t(norm)))
zone_cell <- colMeans(zz[1:3, , drop = FALSE]) - colMeans(zz[4:6, , drop = FALSE])
z[, zone_cell := as.numeric(zone_cell)]
zcov <- z[, .(zonation_6g = mean(zone_cell)), by = donor]
pb <- merge(pb, zcov, by = "donor", all.x = TRUE)

# zonation_6g_pb（拟批量 z；供敏感性/溯源）
pbg <- z[, .(total_umi = sum(total_umi), ASS1 = sum(ASS1), ALB = sum(ALB), PCK1 = sum(PCK1),
             GLUL = sum(GLUL), CYP2E1 = sum(CYP2E1), CYP3A4 = sum(CYP3A4)), by = donor]
for (g in zon6) pbg[[g]] <- log2(1 + pbg[[g]] / pmax(pbg$total_umi, 1) * 1e6)
zpb <- as.matrix(pbg[, ..zon6]); zpb <- t(scale(t(zpb)))
zp <- rowMeans(zpb[, 1:3, drop = FALSE]) - rowMeans(zpb[, 4:6, drop = FALSE])
pb[, zonation_6g_pb := as.numeric(zp[match(donor, pbg$donor)])]

# 列顺序对齐 dcy GSE202379_per_donor_Fig6F.tsv
pb[, stage_cov := stage]
pb[, sex_cov := sex]
setcolorder(pb, c("donor", "stage", "n_hep", "total_umi_hep",
                  paste0(hep_genes, "_umi"), paste0(hep_genes, "_log2cpm"),
                  "stage_cov", "sex_cov", "zonation_6g", "log10_median_UMI",
                  "detection", "positive", "sex", "zonation_6g_pb"))
setorder(pb, donor)
fwrite(pb, file.path(out_dir, "gse202379_per_donor_Fig6F_repro.tsv"), sep = "\t")
fwrite(pb[, .(donor, stage, sex, n_hep, total_umi_hep, zonation_6g, log10_median_UMI,
              detection, positive, zonation_6g_pb)],
       file.path(out_dir, "gse202379_donor_covariates_repro.tsv"), sep = "\t")
cat("donors:", nrow(pb), "\n")
print(head(pb[, .(donor, stage, n_hep, total_umi_hep, MGLL_log2cpm, zonation_6g, log10_median_UMI,
                  detection, positive)], 4))
cat("DONE 05 in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min\n")
