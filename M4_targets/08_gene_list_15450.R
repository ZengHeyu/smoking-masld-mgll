# 08_gene_list_15450.R
# G-M4-5: 追溯 15450 基因清单（上/下调分析所用的共同基因全集）的来源。
# 原文口径（20261127 12_raw_rerun.R）：
#   GSE63067: affy::rma → mapIds(hgu133plus2.db, PROBEID→SYMBOL) → 去 NA → avereps(symbol)
#   GSE89632: limma::read.idat + neqc → bgx Symbol 注释 → 去 NA → avereps(symbol)
#   common <- intersect(rownames(GSE63067), rownames(GSE89632)) → 15450
# 本脚本用两条注释来源分别求 symbol 集合的交集，并与
#   data/M4_targets/raw_limma_15450.tsv (15450) 和 all59.txt (16013) 对比。
# 用法（cwd = workspace 根）：Rscript --vanilla code/M4_targets/08_gene_list_15450.R <data_dir> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[[1]] else "upstream_repro_20261223/data"
out_dir  <- if (length(args) >= 2) args[[2]] else "upstream_repro_20261223/out/M4_gene_list"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
old_work <- "pipeline_from_raw_20261217/02_bulk_ML/out/ref"

suppressPackageStartupMessages(library(data.table))

a <- fread(file.path(old_work, "GSE63067_probe_symbol.tsv"), sep = "\t")
b <- fread(file.path(old_work, "GSE89632_probe_symbol.tsv"), sep = "\t")
a <- a[!is.na(symbol) & nzchar(trimws(symbol))]
b <- b[!is.na(symbol) & nzchar(trimws(symbol))]
a[, symbol := trimws(symbol)]; b[, symbol := trimws(symbol)]
sa <- unique(a$symbol); sb <- unique(b$symbol)
cat("[input] GSE63067 GPL annotation: probes", nrow(a), "unique symbols", length(sa), "\n")
cat("[input] GSE89632 GPL annotation: probes", nrow(b), "unique symbols", length(sb), "\n")

inter_ann <- sort(intersect(sa, sb))
cat("[ann-based] |intersect(sa,sb)| =", length(inter_ann), "\n")

l15450 <- fread(file.path(data_dir, "M4_targets/raw_limma_15450.tsv"), sep = "\t")
g15450 <- unique(l15450[[1]])
l59 <- fread(file.path(data_dir, "M4_targets/all59.txt"), sep = "\t")
g59 <- unique(l59[[1]])
cat("[archive] raw_limma_15450 n =", length(g15450), "; all59 n =", length(g59), "; their intersect =", length(intersect(g15450, g59)), "\n")
cat("[ann-based vs 15450] in both:", length(intersect(inter_ann, g15450)),
    " missing_from_ann:", length(setdiff(g15450, inter_ann)),
    " extra_in_ann:", length(setdiff(inter_ann, g15450)), "\n")
cat("[ann-based vs all59] intersect with all59:", length(intersect(inter_ann, g59)), "\n")

# 备选来源 2：hgu133plus2.db（RMA 后 rownames(es) 的 PROBEID → SYMBOL，与 12_raw_rerun.R 相同）
db_ok <- requireNamespace("hgu133plus2.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE)
if (db_ok) {
  suppressPackageStartupMessages({library(hgu133plus2.db); library(AnnotationDbi)})
  allp <- keys(hgu133plus2.db, keytype = "PROBEID")
  m <- mapIds(hgu133plus2.db, allp, "SYMBOL", "PROBEID")
  sa2 <- unique(unname(m[!is.na(m) & nzchar(m)]))
  inter_db_ann <- sort(intersect(sa2, sb))
  cat("[hgu133plus2.db] unique SYMBOL =", length(sa2), "; |intersect(db,sb)| =", length(inter_db_ann), "\n")
  cat("[db+ann vs 15450] in both:", length(intersect(inter_db_ann, g15450)),
      " missing:", length(setdiff(g15450, inter_db_ann)),
      " extra:", length(setdiff(inter_db_ann, g15450)), "\n")
  cat("[db+ann vs all59] intersect:", length(intersect(inter_db_ann, g59)), "\n")
  fwrite(data.table(gene = sa2), file.path(out_dir, "GSE63067_symbols_hgu133plus2db.tsv"), sep = "\t")
}

# 备选来源 3：GSE89632 的 bgx Symbol 列（限 illuminaHumanv4.db 中存在的探针）
# bgx 是 gzip 压缩文件；用 gzfile 读取注释头（Symbol 列）并取唯一 symbol。
bgx_path <- file.path(old_work, "HumanHT-12_V4_0_R2_15002873_B.bgx")
bgx_ok <- FALSE
if (file.exists(bgx_path)) {
  con <- gzfile(bgx_path, "rt")
  hdr <- readLines(con, n = 1); close(con)
  cat("[bgx] header:", substr(hdr, 1, 120), "\n")
}

# 写出 15450 清单与 setdiff 诊断（清单本身即 raw_limma_15450.tsv 第一列，单一来源）
fwrite(data.table(gene = g15450), file.path(out_dir, "gene_list_15450_from_raw_limma.txt"), sep = "\t")
fwrite(data.table(gene = inter_ann), file.path(out_dir, "symbol_intersection_from_GPL_annotation.tsv"), sep = "\t")

res <- data.table(
  metric = c("n_genes_GSE63067_ann", "n_genes_GSE89632_ann", "n_intersection_ann",
             "n_archive_15450", "overlap_ann_15450", "missing_ann_15450", "extra_ann_15450",
             "overlap_ann_all59", "n_archive_all59", "overlap_15450_all59"),
  value = c(length(sa), length(sb), length(inter_ann), length(g15450),
            length(intersect(inter_ann, g15450)), length(setdiff(g15450, inter_ann)),
            length(setdiff(inter_ann, g15450)), length(intersect(inter_ann, g59)),
            length(g59), length(intersect(g15450, g59)))
)
fwrite(res, file.path(out_dir, "gene_list_15450_summary.tsv"), sep = "\t")
if (length(setdiff(g15450, inter_ann)) > 0)
  fwrite(data.table(gene = setdiff(g15450, inter_ann)), file.path(out_dir, "missing_from_ann_intersection.tsv"), sep = "\t")
if (length(setdiff(inter_ann, g15450)) > 0)
  fwrite(data.table(gene = setdiff(inter_ann, g15450)), file.path(out_dir, "extra_in_ann_intersection.tsv"), sep = "\t")
print(res)
cat("DONE\n")
