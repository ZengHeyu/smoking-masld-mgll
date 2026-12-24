# 09_raw_gene_universe.R
# G-M4-5: 从 GEO 原始芯片文件独立恢复 15450 共同基因清单。
# 严格照 20261127 12_raw_rerun.R 的口径（仅取共同基因，不跑 ComBat/limma）：
#   GSE63067 (18 CEL): affy::rma -> mapIds(hgu133plus2.db, PROBEID->SYMBOL, first) -> 去 NA
#                      -> limma::avereps(ID=symbol)
#   GSE89632 (63 IDAT): limma::read.idat(bgxfile, annotation="Symbol") -> limma::neqc
#                      -> 去 NA Symbol -> limma::avereps(ID=symbol)
#   common <- intersect(rownames(a1), rownames(a2))
# 用法（cwd = workspace 根）：
#   Rscript --vanilla code/M4_targets/09_raw_gene_universe.R <raw_dir> <bgx_file> <data_dir> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
raw_dir  <- if (length(args) >= 1) args[[1]] else "pipeline_from_raw_20261217/02_bulk_ML/out/raw_extracted"
bgx_file <- if (length(args) >= 2) args[[2]] else "pipeline_from_raw_20261217/02_bulk_ML/out/ref/HumanHT-12_V4_0_R2_15002873_B.bgx"
data_dir <- if (length(args) >= 3) args[[3]] else "upstream_repro_20261223/data"
out_dir  <- if (length(args) >= 4) args[[4]] else "upstream_repro_20261223/out/M4_gene_list"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(affy); library(hgu133plus2.db); library(AnnotationDbi)
  library(limma); library(Biobase); library(data.table)
})

## GSE63067
cel <- list.files(file.path(raw_dir, "GSE63067"), pattern = "\\.CEL$", full.names = TRUE)
cat("[GSE63067] CEL files:", length(cel), "\n")
stopifnot(length(cel) == 18)
t0 <- Sys.time()
es <- rma(ReadAffy(filenames = cel))
cat("[GSE63067] rma dim:", paste(dim(es), collapse = " x "), " in", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
sym1 <- mapIds(hgu133plus2.db, rownames(es), "SYMBOL", "PROBEID")
m1 <- exprs(es)
ok <- !is.na(sym1); m1 <- m1[ok, , drop = FALSE]; sym1 <- sym1[ok]
cat("[GSE63067] probes with SYMBOL:", nrow(m1), " unique symbols:", length(unique(sym1)), "\n")
a1 <- avereps(m1, ID = sym1)
rm(es, m1); gc()

## GSE89632
idat <- list.files(file.path(raw_dir, "GSE89632"), pattern = "idat$", full.names = TRUE)
cat("[GSE89632] IDAT files:", length(idat), "\n")
stopifnot(length(idat) == 63)
t0 <- Sys.time()
x2 <- read.idat(idat, bgxfile = bgx_file, annotation = "Symbol", verbose = FALSE)
y2 <- neqc(x2)
cat("[GSE89632] neqc dim:", paste(dim(y2), collapse = " x "), " in", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
sym2 <- y2$genes$Symbol; m2 <- y2$E
ok <- !is.na(sym2); m2 <- m2[ok, , drop = FALSE]; sym2 <- sym2[ok]
cat("[GSE89632] probes with Symbol:", nrow(m2), " unique symbols:", length(unique(sym2)), "\n")
a2 <- avereps(m2, ID = sym2)
rm(x2, y2, m2); gc()

common <- sort(intersect(rownames(a1), rownames(a2)))
cat("[common] |intersect(a1,a2)| =", length(common), "\n")

l15450 <- fread(file.path(data_dir, "M4_targets/raw_limma_15450.tsv"), sep = "\t"); g15450 <- unique(l15450[[1]])
l59 <- fread(file.path(data_dir, "M4_targets/all59.txt"), sep = "\t"); g59 <- unique(l59[[1]])
cat("[vs 15450 archive] overlap:", length(intersect(common, g15450)),
    " missing:", length(setdiff(g15450, common)), " extra:", length(setdiff(common, g15450)), "\n")
cat("[vs all59 archive] shared:", length(intersect(common, g59)), "\n")

fwrite(data.table(gene = rownames(a1)), file.path(out_dir, "raw_GSE63067_symbols.tsv"), sep = "\t")
fwrite(data.table(gene = rownames(a2)), file.path(out_dir, "raw_GSE89632_symbols.tsv"), sep = "\t")
fwrite(data.table(gene = common), file.path(out_dir, "raw_common_genes_rebuilt.tsv"), sep = "\t")

res <- data.table(
  metric = c("n_CEL", "n_IDAT", "n_genes_GSE63067_raw", "n_genes_GSE89632_raw", "n_common_raw",
             "n_archive_15450", "overlap_raw_15450", "missing_raw_15450", "extra_raw_15450",
             "n_archive_all59", "overlap_raw_all59"),
  value = c(length(cel), length(idat), nrow(a1), nrow(a2), length(common), length(g15450),
            length(intersect(common, g15450)), length(setdiff(g15450, common)), length(setdiff(common, g15450)),
            length(g59), length(intersect(common, g59)))
)
fwrite(res, file.path(out_dir, "raw_gene_universe_summary.tsv"), sep = "\t")
print(res)
if (length(setdiff(g15450, common)) > 0)
  fwrite(data.table(gene = setdiff(g15450, common)), file.path(out_dir, "raw_missing_vs_15450.tsv"), sep = "\t")
if (length(setdiff(common, g15450)) > 0)
  fwrite(data.table(gene = setdiff(common, g15450)), file.path(out_dir, "raw_extra_vs_15450.tsv"), sep = "\t")
cat("DONE\n")
