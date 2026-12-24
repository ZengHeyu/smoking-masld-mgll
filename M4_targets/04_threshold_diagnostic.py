#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M4-1 阈值边界诊断：解释 2529 vs 2528（及 1543↑/985↓）差异。

比较：
  A. 冻结 legacy59 all59.txt（Rwork/repro/v2/01_bulk/legacy59）
  B. 2026-12-17 从 Series Matrix 重跑出的 all59.txt（pipeline_from_raw_20261217/02_bulk_ML/out/legacy59）
  C. dcy 交接包提交者矩阵 limma_全部基因.tsv（16013 基因）
  D. dcy 交接包原始重跑矩阵 原始重跑_limma_15450基因.tsv（15450 基因）

输出：out/M4_threshold/阈值边界诊断.json、边界基因.tsv
"""
import argparse
import csv
import json
from pathlib import Path

DEFAULT_OUT = Path(__file__).resolve().parents[2] / "out" / "M4_threshold"


def load_table(path, key_col):
    out = {}
    with open(path, encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = (r.get(key_col) or "").strip()
            if g:
                out[g] = {"logFC": float(r["logFC"]), "adj.P.Val": float(r["adj.P.Val"]), "t": float(r["t"])}
    return out


def counts(d, op, fc=0.25, fdr=0.05):
    if op == "ge":
        up = sum(1 for v in d.values() if v["logFC"] >= fc and v["adj.P.Val"] < fdr)
        dn = sum(1 for v in d.values() if v["logFC"] <= -fc and v["adj.P.Val"] < fdr)
    else:
        up = sum(1 for v in d.values() if v["logFC"] > fc and v["adj.P.Val"] < fdr)
        dn = sum(1 for v in d.values() if v["logFC"] < -fc and v["adj.P.Val"] < fdr)
    return {"up": up, "down": dn, "total": up + dn}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--frozen", required=True)
    ap.add_argument("--rerun", required=True)
    ap.add_argument("--dcy-sub", default="")
    ap.add_argument("--dcy-raw", default="")
    ap.add_argument("--outdir", default=str(DEFAULT_OUT))
    args = ap.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    tables = {}
    tables["A_frozen_legacy59"] = load_table(args.frozen, "id")
    tables["B_rerun_seriesmatrix59"] = load_table(args.rerun, "id")
    if args.dcy_sub:
        tables["C_dcy_submitted16013"] = load_table(args.dcy_sub, "id")
    if args.dcy_raw:
        tables["D_dcy_raw15450"] = load_table(args.dcy_raw, "gene")

    report = {"tables": {}, "note": "阈值：|logFC| 与 0.25 比较，adj.P.Val < 0.05"}
    for name, d in tables.items():
        report["tables"][name] = {
            "n_genes": len(d),
            "ge": counts(d, "ge"),
            "gt": counts(d, "gt"),
        }
    ga, gb = tables["A_frozen_legacy59"], tables["B_rerun_seriesmatrix59"]
    sig_a = {g for g, v in ga.items() if abs(v["logFC"]) >= 0.25 and v["adj.P.Val"] < 0.05}
    sig_b = {g for g, v in gb.items() if abs(v["logFC"]) >= 0.25 and v["adj.P.Val"] < 0.05}
    report["A_vs_B"] = {
        "only_in_frozen": {g: ga[g] for g in sorted(sig_a - sig_b)},
        "only_in_rerun": {g: gb[g] for g in sorted(sig_b - sig_a)},
        "max_abs_diff_logFC": max(abs(ga[g]["logFC"] - gb[g]["logFC"]) for g in ga if g in gb),
        "max_abs_diff_t": max(abs(ga[g]["t"] - gb[g]["t"]) for g in ga if g in gb),
    }
    # 两套表 |logFC| 在阈值 ±0.002 且显著的边界基因
    boundary = []
    for name, d in tables.items():
        for g, v in d.items():
            if v["adj.P.Val"] < 0.05 and abs(abs(v["logFC"]) - 0.25) < 0.002:
                boundary.append(
                    {
                        "table": name,
                        "gene": g,
                        "logFC": v["logFC"],
                        "adj.P.Val": v["adj.P.Val"],
                        "pass_ge_0.25": abs(v["logFC"]) >= 0.25,
                    }
                )
    boundary.sort(key=lambda x: (x["gene"], x["table"]))

    with open(out / "阈值边界诊断.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    with open(out / "边界基因.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["table", "gene", "logFC", "adj.P.Val", "pass_ge_0.25"], delimiter="\t")
        w.writeheader()
        w.writerows(boundary)
    print(json.dumps(report, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
