#!/usr/bin/env Rscript
# G-M4-3 (part): rerun the legacy 58-sample raw-chip flow (RMA/neqc symbol matrices
# -> 15737 common genes -> ComBat -> limma) and compare cell-by-cell with archived
# 24935_merge_raw.combat.txt and 24929_all_raw.txt.
# Usage: Rscript --vanilla 12_m4_legacy58_check.R <out_raw_dir> <step8_merge.normalize.txt> <archive_dir> <outdir>
suppressMessages({ library(data.table); library(limma); library(sva) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("need 4 args: out_raw_dir step8_merge.normalize.txt archive_dir outdir")
rawdir <- args[1]; step8 <- args[2]; arch <- args[3]; outdir <- args[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

ft <- function(f) fread(f, sep = "\t", header = TRUE, data.table = FALSE, showProgress = FALSE)
as_mat <- function(f) {
  d <- ft(f); rn <- d[[1]]; m <- as.matrix(d[, -1, drop = FALSE]); rownames(m) <- rn
  storage.mode(m) <- "double"; m
}

m67 <- as_mat(file.path(rawdir, "GSE63067_rma_symbol.txt"))
m89 <- as_mat(file.path(rawdir, "GSE89632_neqc_symbol.txt"))
cat("raw symbol dims:", dim(m67), "|", dim(m89), "\n")

hdr <- strsplit(readLines(step8, n = 1), "\t")[[1]][-1]
grp <- data.frame(old = hdr,
                  GSM = sub("^([^_]+)_(GSM[0-9]+)_(Control|Treat)$", "\\2", hdr),
                  Type = sub("^([^_]+)_(GSM[0-9]+)_(Control|Treat)$", "\\3", hdr),
                  stringsAsFactors = FALSE)
cat("58-sample groups:", paste(names(table(grp$Type)), table(grp$Type), sep = "=", collapse = ", "), "\n")

sel67 <- grp$GSM[grepl("GSE63067", grp$old)]
sel89 <- grp$GSM[grepl("GSE89632", grp$old)]
gsm67v <- sub("^(GSM[0-9]+).*$", "\\1", colnames(m67))
gsm89v <- sub("^(GSM[0-9]+).*$", "\\1", colnames(m89))
i67 <- match(sel67, gsm67v); i89 <- match(sel89, gsm89v)
cat("matched GSE63067:", sum(!is.na(i67)), "/", length(sel67),
    "| GSE89632:", sum(!is.na(i89)), "/", length(sel89), "\n")
stopifnot(!any(is.na(i67)), !any(is.na(i89)))
m67s <- m67[, i67, drop = FALSE]
m89s <- m89[, i89, drop = FALSE]

genes <- intersect(rownames(m67s), rownames(m89s))
cat("common genes:", length(genes), "\n")
allTab <- cbind(m67s[genes, , drop = FALSE], m89s[genes, , drop = FALSE])
batch <- c(rep(1, length(sel67)), rep(2, length(sel89)))
type <- c(grp$Type[match(sel67, grp$GSM)], grp$Type[match(sel89, grp$GSM)])
cat("merged:", dim(allTab), "\n")

comb <- ComBat(allTab, batch, par.prior = TRUE)
design <- model.matrix(~ 0 + factor(type))
colnames(design) <- c("Control", "Treat")
fit <- lmFit(comb, design)
fit2 <- eBayes(contrasts.fit(fit, makeContrasts(Treat - Control, levels = design)))
allDiff <- topTable(fit2, adjust = "fdr", number = 200000, sort.by = "P")
allDiff$id <- rownames(allDiff)

# ---- compare combat matrix to archive 24935 ----
arch_comb <- as_mat(file.path(arch, "24935_merge_raw.combat.txt"))
cat("archive combat dims:", dim(arch_comb), "\n")
cg <- intersect(rownames(comb), rownames(arch_comb))
cs <- intersect(colnames(comb), colnames(arch_comb))
d_comb <- abs(comb[cg, cs, drop = FALSE] - arch_comb[cg, cs, drop = FALSE])
comb_maxdiff <- max(d_comb)
comb_meandiff <- mean(d_comb)
cat("combat: common genes", length(cg), "common samples", length(cs),
    "max|diff|", comb_maxdiff, "mean|diff|", comb_meandiff, "\n")

# ---- compare limma table to archive 24929 ----
arch_all <- ft(file.path(arch, "24929_all_raw.txt"))
arch_all$id <- as.character(arch_all$id)
cmn <- intersect(allDiff$id, arch_all$id)
x <- allDiff[match(cmn, allDiff$id), ]
y <- arch_all[match(cmn, arch_all$id), ]
cmp_cols <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")
for (cc in cmp_cols) {
  cat(sprintf("limma %s: max|diff| %.3e", cc, max(abs(x[[cc]] - y[[cc]]), na.rm = TRUE)))
  cat("\n")
}
max_logFC <- max(abs(x$logFC - y$logFC), na.rm = TRUE)
max_t <- max(abs(x$t - y$t), na.rm = TRUE)
max_adjP <- max(abs(x$adj.P.Val - y$adj.P.Val), na.rm = TRUE)

sig <- allDiff[allDiff$adj.P.Val < 0.05 & abs(allDiff$logFC) >= 0.25, ]
up <- sum(sig$logFC > 0); dn <- sum(sig$logFC < 0)
cat("DEG(0.25,FDR<0.05):", nrow(sig), "| up:", up, "| down:", dn, "\n")

# ---- gene-set relation: 15737 (this flow) vs rebuilt raw universe (15474) ----
univ15474 <- read.delim(file.path(dirname(outdir), "M4_gene_list", "raw_common_genes_rebuilt.tsv"),
                        header = TRUE, stringsAsFactors = FALSE)[[1]]
ov <- length(intersect(genes, univ15474))
cat("legacy15737 vs rebuilt15474 overlap:", ov, "\n")

summ <- data.frame(
  metric = c("n_symbols_GSE63067", "n_symbols_GSE89632", "n_common_genes_legacy58",
             "n_samples", "combat_common_genes", "combat_common_samples",
             "combat_max_abs_diff", "combat_mean_abs_diff",
             "limma_max_abs_dlogFC", "limma_max_abs_dt", "limma_max_abs_dadjP",
             "n_deg", "n_up", "n_down", "overlap_with_rebuilt15474"),
  value = c(nrow(m67), nrow(m89), length(genes), ncol(allTab), length(cg), length(cs),
            comb_maxdiff, comb_meandiff, max_logFC, max_t, max_adjP,
            nrow(sig), up, dn, ov), stringsAsFactors = FALSE)
write.table(summ, file.path(outdir, "legacy58_check_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(id = setdiff(genes, univ15474)), file.path(outdir, "legacy15737_only_vs_15474.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(id = setdiff(univ15474, genes)), file.path(outdir, "rebuilt15474_only_vs_15737.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("WROTE", file.path(outdir, "legacy58_check_summary.tsv"), "\n")
