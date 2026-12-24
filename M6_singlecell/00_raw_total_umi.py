# -*- coding: utf-8 -*-
"""M6 补充输入：逐细胞原始总 UMI（基因过滤前，全 36,601 基因矩阵）。

复现发现：dcy 冻结表 GSE289173_donor_celltype_aggregates.tsv.gz 的 total_umi /
sum_log1p_cp10k 分母是 `min.cells = 3` 基因过滤之前、供体原矩阵的全基因 colSums；
Seurat 对象的 counts 层已滤走 4,165 个基因，colSums 会略小（相对 ~2e-4）。
本脚本从 48 个 original matrix.mtx.gz 重算每个 QC 后细胞的 raw total UMI，
供 03_aggregate_pairing_stage.R 用作 lib。

输出: out/M6_singlecell/gse289173_cell_total_umi_raw.tsv.gz  (cell, total_umi_raw)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io

root = Path(sys.argv[1] if len(sys.argv) > 1 else "upstream_repro_20261223")
raw = root / "data" / "M6_singlecell" / "raw" / "GSE289173"
out = root / "out" / "M6_singlecell"
meta = pd.read_csv(out / "gse289173_sample_meta.tsv", sep="\t")
cm = pd.read_csv(out / "gse289173_cell_meta.tsv.gz", sep="\t", usecols=["cell", "sample"])
rows = []
for gsm, sid in zip(meta["gsm"], meta["id"]):
    mf = raw / f"{gsm}_{sid}_matrix.mtx.gz"
    bf = raw / f"{gsm}_{sid}_barcodes.tsv.gz"
    X = scipy.io.mmread(str(mf)).tocsc()
    bc = pd.read_csv(bf, header=None)[0].astype(str).tolist()
    tot = np.asarray(X.sum(axis=0)).ravel()
    s = pd.Series(tot, index=bc)
    kept = cm.loc[cm["sample"] == sid, "cell"].str.split("__", n=1).str[1]
    vals = s.reindex(kept.values).values
    if np.isnan(np.asarray(vals, dtype=float)).any():
        raise SystemExit(f"barcode mismatch for {sid}")
    rows.append(pd.DataFrame({"cell": sid + "__" + kept.values, "total_umi_raw": vals}))
    print(gsm, sid, X.shape, "kept", len(kept), "sum", int(vals.sum()), flush=True)
res = pd.concat(rows, ignore_index=True)
assert len(res) == 106022, len(res)
res.to_csv(out / "gse289173_cell_total_umi_raw.tsv.gz", sep="\t", index=False)
print("written", len(res), "cells, total", int(res["total_umi_raw"].sum()))
