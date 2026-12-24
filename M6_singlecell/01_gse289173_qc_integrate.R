# 01_gse289173_qc_integrate.R
# 目的：从 GEO 原始 10x 矩阵（GSE289173_RAW.tar 解包后的 48 个供体）重建
#       QC → 合并 → Seurat 标准化/PCA/聚类/UMAP 对象（未注释）。
# 输入：
#   out/raw/GSE289173/GSM*_<donor>_{barcodes,features,matrix}.{tsv,mtx}.gz (144 文件)
#   <raw GEO>/GSE289173/series_matrix_metadata.txt.gz（供体 id、group、sex）
# 输出：
#   out/gse289173_sample_meta.tsv            (gsm,id,group,sex)
#   out/gse289173_qc_by_sample.tsv           (每供体 raw 核数/保留核数)
#   out/gse289173_qc_integrate.rds           (106,022 核 Seurat 对象，含 UMAP/簇)
#   out/gse289173_cluster_call.tsv           (27 簇 × 12 类 marker 得分与自动注释)
# 环境：R 4.5.1, Seurat/SeuratObject/Matrix/data.table；内存需求约 10–14 GB
# 预计耗时：20–50 分钟（PCA/FindNeighbors/UMAP 为主）
# 口径：与 W\Rwork\repro\v2\05_perturb\scripts\F4_rebuild_289173.R 完全一致：
#   nFeature 200–6000、nCount>=500、pct.mt<10、每供体首次 set.seed(1) 后只保留前 2500 个核、
#   共有基因、min.cells=3、NormalizeData/2000 HVG/ScaleData/PCA(30)/FindNeighbors(1:20)/
#   FindClusters(res=0.5)/RunUMAP(1:20)。不做 Harmony、不写批次校正，以免改变簇编号与注释。

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
})

# --- 路径：由脚本位置推导，避免命令行传中文路径导致的编码问题 ---
args <- commandArgs(FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
script <- normalizePath(script)
root <- Sys.getenv("MASLD_M6_ROOT", unset = dirname(dirname(dirname(script))))
raw_dir <- file.path(root, "data", "M6_singlecell", "raw", "GSE289173")
meta_gz <- Sys.getenv("MASLD_M6_META", unset = file.path(root, "data", "M6_singlecell", "meta", "GSE289173_series_matrix_metadata.txt.gz"))
out_dir <- Sys.getenv("MASLD_M6_OUT", unset = file.path(root, "out", "M6_singlecell"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
cat("[start]", format(t0), "\n")

# --- 1) 解析 GEO series_matrix 元数据（供体 id / group / sex）---
cn <- readLines(gzfile(meta_gz), warn = FALSE, encoding = "UTF-8")
get_row <- function(key) {
  ln <- grep(paste0("^", key), cn, value = TRUE)[1]
  if (is.na(ln)) stop("metadata row not found: ", key)
  x <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", x)
}
ttl <- get_row("!Sample_title")
gsm <- get_row("!Sample_geo_accession")
ch  <- cn[grepl("^!Sample_characteristics_ch1", cn)]
grp_ln <- ch[grepl("disease group:", ch)][1]
sex_ln <- ch[grepl("Sex:", ch)][1]
gv <- function(ln, pref) {
  x <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1]
  x <- gsub('^"|"$', "", x)
  sub(paste0("^", pref, ":\\s*"), "", x)
}
grp <- gv(grp_ln, "disease group")
sex <- gv(sex_ln, "Sex")
stopifnot(length(ttl) == 48, length(gsm) == 48, length(grp) == 48, length(sex) == 48)
meta <- data.table(gsm = gsm, id = ttl, group = grp, sex = sex)
cat("samples:", nrow(meta), " unique donors:", uniqueN(meta$id), "\n")
print(table(meta$group))
fwrite(meta, file.path(out_dir, "gse289173_sample_meta.tsv"), sep = "\t")

# --- 2) 逐供体读入 + QC（与 F4 完全一致）---
mat_list <- list(); qc <- list(); keep_cells <- list()
for (i in seq_len(nrow(meta))) {
  g <- meta$gsm[i]; id <- meta$id[i]
  pre <- list.files(raw_dir, pattern = g, full.names = TRUE)
  mf <- pre[grepl("matrix", pre)]; ff <- pre[grepl("features", pre)]; bf <- pre[grepl("barcodes", pre)]
  stopifnot(length(mf) == 1, length(ff) == 1, length(bf) == 1)
  m <- readMM(mf)
  ft <- fread(ff, header = FALSE, sep = "\t")
  bc <- fread(bf, header = FALSE)[[1]]
  # 确认文件名中的供体 id 与元数据一致
  fn_donor <- sub("^GSM[0-9]+_", "", sub("_barcodes\\.tsv\\.gz$", "", basename(bf)))
  if (!identical(fn_donor, id)) stop("donor id mismatch: ", fn_donor, " vs ", id)
  rownames(m) <- make.unique(ft$V2, sep = "__")
  colnames(m) <- paste(id, bc, sep = "__")
  mt <- grepl("^MT-", rownames(m))
  nf <- Matrix::colSums(m > 0); nc <- Matrix::colSums(m)
  pctmt <- Matrix::colSums(m[mt, , drop = FALSE]) / nc * 100
  keep <- nf >= 200 & nf <= 6000 & nc >= 500 & pctmt < 10
  cap <- 2500
  if (sum(keep) > cap) { set.seed(1); idx <- which(keep); keep[idx[-seq_len(cap)]] <- FALSE }
  mat_list[[id]] <- m[, keep, drop = FALSE]
  keep_cells[[id]] <- colnames(m)[keep]
  qc[[g]] <- data.table(gsm = g, id = id, group = meta$group[i], sex = meta$sex[i],
                        raw = length(keep), kept = sum(keep))
  if (i %% 8 == 0 || i == nrow(meta))
    cat(sprintf("  [%02d/%02d] %-10s %-12s kept=%5d\n", i, nrow(meta), id, g, sum(keep)))
  rm(m); gc(verbose = FALSE)
}
qc <- rbindlist(qc)
fwrite(qc, file.path(out_dir, "gse289173_qc_by_sample.tsv"), sep = "\t")
cat("QC kept cells total:", sum(qc$kept), "\n")
stopifnot(sum(qc$kept) == 106022L)

# --- 3) 合并 + 聚类 ---
gs <- Reduce(intersect, lapply(mat_list, rownames))
cat("shared genes:", length(gs), "\n")
cnt <- do.call(cbind, lapply(mat_list, function(x) x[gs, , drop = FALSE]))
rm(mat_list); gc(verbose = FALSE)

donor <- sub("__.*$", "", colnames(cnt))
obj <- CreateSeuratObject(counts = cnt, project = "GSE289173", min.cells = 3)
obj$sample <- donor[match(colnames(obj), colnames(cnt))]
obj$group  <- meta$group[match(obj$sample, meta$id)]
obj$sex    <- meta$sex[match(obj$sample, meta$id)]
if (anyNA(obj$sample) || anyNA(obj$group)) stop("sample/group assignment failed (NA)")
fwrite(data.table(cell = colnames(cnt), sample = donor),
       file.path(out_dir, "gse289173_cell_donor.tsv"), sep = "\t")
rm(cnt); gc(verbose = FALSE)
cat("object dims:", paste(dim(obj), collapse = " x "), "\n")

obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:20, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:20, verbose = FALSE)

saveRDS(obj, file.path(out_dir, "gse289173_qc_integrate.rds"))
cat("clusters:", uniqueN(obj$seurat_clusters), " cells:", ncol(obj), "\n")
cat("celltype not yet assigned (run 02_annotate_export.R)\n")
dt <- as.difftime(Sys.time() - t0, units = "mins")
cat(sprintf("DONE 01 in %.1f min\n", as.numeric(dt)))
