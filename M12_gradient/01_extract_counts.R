#!/usr/bin/env Rscript
# 01_extract_counts.R
# TS34 (G-M12-1) depth-matched MGLL+ vs MGLL- gradient:
# extract per-nucleus counts for the 18 DRG genes + MGLL on the QC_main hepatocyte subsets.
# Usage: Rscript 01_extract_counts.R <M6_out_dir> <M12_out_dir>
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(Matrix); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
m6 <- if (length(args) >= 1) args[1] else "out/M6_singlecell"
outd <- if (length(args) >= 2) args[2] else "out/M12_gradient"
dir.create(outd, showWarnings = FALSE, recursive = TRUE)

genes <- c("HAL","SDS","SLC7A2","CUX2","PSD3","AC007319.1","ABI2","DCXR","RHEB",
           "AC068631.1","ZBTB20-AS5","CFAP57","ADH1A","ADH1B","AP002026.1","ADH4",
           "BX284613.2","SLCO1B3")
need <- c("MGLL", genes)

# ---- GSE289173: annotated object (32436 x 106022), QC_main hepatocyte cells (36,321) ----
obj <- readRDS(file.path(m6, "gse289173_annotated.rds"))
cat("GSE289173 object:", paste(dim(obj), collapse = " x "), "\n")
qc <- fread(if (length(args) >= 3) args[3] else "work/gse289173_qc36321_cells.csv")$cell
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
miss <- setdiff(need, rownames(cnt))
if (length(miss)) {
  # feature names may have dashes instead of underscores
  alt <- gsub("_", "-", miss)
  ok <- alt %in% rownames(cnt)
  cat("missing genes:", paste(miss, collapse=","), " alt-found:", paste(alt[ok], collapse=","), "\n")
  for (k in which(ok)) {
    rn <- rownames(cnt); rn[rn == alt[k]] <- miss[k]; rownames(cnt) <- rn
  }
}
stopifnot(all(need %in% rownames(cnt)))
cells <- intersect(qc, colnames(cnt))
stopifnot(length(cells) == 36321L)
sub <- as.matrix(t(cnt[need, cells, drop = FALSE]))
tot <- fread(file.path(m6, "gse289173_cell_total_umi_raw.tsv.gz"))
idx <- match(cells, tot$cell)
dt <- data.table(cell = cells, donor = obj$sample[match(cells, colnames(obj))],
                 total_umi = tot$total_umi_raw[idx])
dt <- cbind(dt, as.data.table(sub))
fwrite(dt, file.path(outd, "gse289173_cell_gradient_counts.tsv.gz"), sep = "\t")
cat("GSE289173 wrote", nrow(dt), "cells; donors", uniqueN(dt$donor), "\n")

# ---- GSE202379: official AllCells object, QC_main hepatocyte cells (40,892) ----
rds <- Sys.getenv("MASLD_GSE202379_RDS", "")
if (nzchar(rds)) {
  obj2 <- readRDS(rds)
  cat("GSE202379 object:", paste(dim(obj2), collapse = " x "), "\n")
  qc2 <- fread(file.path(m6, "gse202379_qc40892_cells.tsv.gz"))
  cnt2 <- LayerData(obj2, assay = "RNA", layer = "counts")
  miss2 <- setdiff(need, rownames(cnt2))
  if (length(miss2)) {
    alt <- gsub("_", "-", miss2); ok <- alt %in% rownames(cnt2)
    cat("missing genes GSE202379:", paste(miss2, collapse=","), " alt-found:", paste(alt[ok], collapse=","), "\n")
  }
  stopifnot(all(need %in% rownames(cnt2)))
  cells2 <- intersect(qc2$cell, colnames(cnt2))
  stopifnot(length(cells2) == 40892L)
  sub2 <- as.matrix(t(cnt2[need, cells2, drop = FALSE]))
  dt2 <- data.table(cell = cells2, donor = qc2$donor[match(cells2, qc2$cell)],
                    total_umi = qc2$total_umi[match(cells2, qc2$cell)])
  dt2 <- cbind(dt2, as.data.table(sub2))
  fwrite(dt2, file.path(outd, "gse202379_cell_gradient_counts.tsv.gz"), sep = "\t")
  cat("GSE202379 wrote", nrow(dt2), "cells; donors", uniqueN(dt2$donor), "\n")
} else {
  cat("MASLD_GSE202379_RDS not set: skip GSE202379\n")
}
cat("DONE\n")
