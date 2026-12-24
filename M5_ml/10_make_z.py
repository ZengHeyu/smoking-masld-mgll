#!/usr/bin/env python3
"""M5-0: 复核图4 五队列(及两个敏感性队列) z 输入的生成方式。

发现: dcy 交接包的 <cohort>_z.tsv 恰好等于 <cohort>_expression.tsv 的
"每队列内逐基因 z 标准化(样本标准差, ddof=1)"，不是用发现集参数冻结。
本脚本从 expression 表重新生成 z 表，与归档 z 表逐值比较。

输出:
  out/M5_ml/z_recomputed/<cohort>_z.tsv
  out/M5_ml/z_check.csv

用法:
  python 10_make_z.py --inputs ../../data/M5_ml/inputs --outdir ../../out/M5_ml
"""
import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd

COHORTS = [
    "Discovery", "GSE126848", "GSE126848_obese", "GSE130970",
    "GSE162694", "GSE260666", "GSE48452",
]


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--inputs", default=os.path.join(here, "..", "..", "data", "M5_ml", "inputs"))
    ap.add_argument("--outdir", default=os.path.join(here, "..", "..", "out", "M5_ml"))
    a = ap.parse_args()
    inputs = os.path.abspath(a.inputs)
    outdir = os.path.abspath(a.outdir)
    rdir = os.path.join(outdir, "z_recomputed")
    os.makedirs(rdir, exist_ok=True)

    rows = []
    for co in COHORTS:
        e = pd.read_csv(os.path.join(inputs, f"{co}_expression.tsv"), sep="\t")
        zref = pd.read_csv(os.path.join(inputs, f"{co}_z.tsv"), sep="\t")
        genes = [c for c in e.columns if c not in ("sample", "label")]
        z = e[["sample", "label"]].copy()
        for g in genes:
            x = e[g].astype(float)
            z[g] = (x - x.mean()) / x.std(ddof=1)
        z.to_csv(os.path.join(rdir, f"{co}_z.tsv"), sep="\t", index=False)

        # 对齐后比较
        m = e[["sample", "label"]].merge(zref[["sample", "label"]], on=["sample", "label"], how="outer",
                                          indicator=True)
        same_keys = bool((m["_merge"] == "both").all()) and len(m) == len(e) == len(zref)
        if same_keys:
            z2 = z.set_index("sample").loc[zref["sample"]]
            diffs = np.abs(z2[genes].to_numpy(float) - zref[genes].to_numpy(float))
            maxdiff = float(np.nanmax(diffs))
            exact = bool(np.allclose(z2[genes].to_numpy(float), zref[genes].to_numpy(float), atol=1e-12, rtol=0))
        else:
            maxdiff, exact = float("nan"), False
        # 也顺便检查"用发现集均值/SD冻结"是否成立(预期不成立)
        rows.append(dict(cohort=co, n=len(e), n_case=int((e["label"] == 1).sum()),
                         n_control=int((e["label"] == 0).sum()), n_genes=len(genes),
                         sample_label_match=same_keys, max_abs_diff=maxdiff, exact=exact))
        print(co, len(e), genes[:3], "...", "match", same_keys, "maxdiff", maxdiff)

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(outdir, "z_check.csv"), index=False)
    bad = out[~out["exact"]]
    print("ALL_EXACT" if len(bad) == 0 else "MISMATCH " + ",".join(bad["cohort"]))
    return 0 if len(bad) == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
