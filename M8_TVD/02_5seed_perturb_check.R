# 02_5seed_perturb_check.R
# G-M8-6: re-run the MGLL virtual knockout for the 5 seeds from the cached scTenifoldNet
# networks (pipeline_from_raw_20261217/05_virtualko/out/cache/net_seed2001..2005.rds),
# then verify 32750_P0_MGLL_18DRG_5seed_traceability.tsv and 34893_MGLL_5seed_median_Z.tsv.
#
# Usage: Rscript 02_5seed_perturb_check.R <W_ROOT> <OUT_DIR> [seeds, e.g. 2001 or 2001,2002]
# Replicates 05_virtualko/scripts/05_perturb_seeds.R perturb_once(): null call first
# (consumes RNG like the original full run), then MGLL knockout.
args <- commandArgs(trailingOnly = TRUE)
W <- args[1]
out_dir <- args[2]
seeds <- if (length(args) >= 3) as.integer(strsplit(args[3], ",")[[1]]) else 2001:2005
suppressPackageStartupMessages({
  library(Matrix); library(data.table); library(scTenifoldNet); library(scTenifoldKnk); library(RhpcBLASctl)
})
blas_set_num_threads(1L); omp_set_num_threads(1L)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cache_dir <- file.path(W, "pipeline_from_raw_20261217/05_virtualko/out/cache")

for (s in seeds) {
  f <- file.path(out_dir, sprintf("mgll_pert_seed%d.tsv", s))
  if (file.exists(f)) { cat("skip existing", f, "\n"); next }
  net <- readRDS(file.path(cache_dir, sprintf("net_seed%d.rds", s)))
  gene_names <- sort(rownames(net$wt))
  wt <- net$wt[gene_names, gene_names]
  t0 <- proc.time()[["elapsed"]]
  set.seed(as.integer(s))
  alignment0 <- manifoldAlignment(wt, wt, d = 2L, nCores = 1L)
  znull <- dRegulation(alignment0, gKO = NULL)
  nullmax <- max(znull$distance)
  ko <- wt
  ko["MGLL", ] <- 0
  set.seed(as.integer(s))
  alignment <- manifoldAlignment(wt, ko, d = 2L, nCores = 1L)
  z <- dRegulation(alignment, gKO = "MGLL")
  z <- as.data.table(z)
  # correction branch from 05_perturb_seeds.R: if MGLL counts are all zero, zero out stats
  if (all(wt["MGLL", ] == 0)) z[, `:=`(distance = 0, Z = 0, p.adj = 1)]
  z[, seed := s]
  fwrite(z, f, sep = "\t")
  cat(sprintf("seed %d done: %d genes in %.1f s; null_max=%.2e; MGLL zero counts=%s\n",
              s, nrow(z), proc.time()[["elapsed"]] - t0, nullmax, all(wt["MGLL", ] == 0)))
  flush.console()
}
cat("DONE 02_5seed_perturb_check\n")
