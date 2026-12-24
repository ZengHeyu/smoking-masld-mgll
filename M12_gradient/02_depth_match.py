#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
TS34 / G-M12-1: 同供体同测序深度匹配的 MGLL 检出核 vs 未检出核配对差异汇总.

输入 (由 01_extract_counts.R 产出):
  --m12-dir  out/M12_gradient   (gse289173_cell_gradient_counts.tsv.gz / gse202379_...)
  --arc-dir  复核02/逐图归档/数据和历史输出 (00824_... / 00820_..., 可选; 给了就逐列对照)
输出:
  out/M12_gradient/TS34_rebuilt_<cohort>.tsv
  out/M12_gradient/G_M12_1_compare_to_archive.json

方法（操作化重建口径；归档未留下原匹配脚本，故此为本轮独立重写的明确口径）:
  1. 表达量 = log1p(count / total_umi * 1e4)，只用原始 counts。
  2. 供体入组：MGLL 检出核 (MGLL count>0) 与未检出核 (MGLL==0) 各 >= --min-cells (默认 30)。
     该门槛在本数据上恰好给出 GSE289173 45 个、GSE202379 38 个供体，与归档 n_donors 一致。
  3. 同深度匹配：供体内按 total_umi 的 --nbin (默认 10) 个等频分位层分层；每层在两臂各随机抽
     m_k = min(n_pos_k, n_neg_k) 个核；层均数按 m_k 加权 => 供体-基因的检出/未检出均值。
  4. 供体间等权求 mean_pos / mean_neg；mean_diff = 供体配对差 (pos-neg) 的均值。
  5. hl_diff = Hodges-Lehmann 单样本估计 (Walsh 平均的中位数)。
     CI = Walsh 平均顺序统计量 (正态近似次序 k)，p_wilcox = 单样本 Wilcoxon signed-rank 精确检验。
  6. n_pos_donors / pct_pos_donors；BH-FDR 在 18 个 DRG 基因内重算 (fdr_drg18)。
     归档 fdr_all 是全转录组 BH 口径，此处无法（未提取全基因矩阵）重算，仅记录。

注: 随机子采样固定 seed，因此脚本确定可重复；不同 seed 的数值会在小节里汇总（--nseeds）。
"""
import argparse, json, os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, rankdata


def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        j = order[i]
        val = min(prev, p[j] * n / (i + 1))
        q[j] = val
        prev = val
    return q


def wilcoxon_p(d):
    try:
        return float(wilcoxon(d, alternative="two-sided", method="exact").pvalue)
    except Exception:
        return float(wilcoxon(d, alternative="two-sided", method="approx").pvalue)


def hl_walsh(d, conf=0.95):
    n = len(d)
    w = np.array([(d[i] + d[j]) / 2.0 for i in range(n) for j in range(i, n)])
    w.sort()
    hl = float(np.median(w))
    from scipy.stats import norm
    z = norm.ppf(0.5 + conf / 2.0)
    k = int(np.floor(n * (n + 1) / 4.0 - z * np.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)))
    k = max(k, 1)
    lo = float(w[k - 1]); hi = float(w[len(w) - k])
    return hl, lo, hi


def match_one_cohort(df, genes, min_cells=30, nbin=10, seed=20261223):
    rng = np.random.default_rng(seed)
    d = df.reset_index(drop=True)
    # 供体入组
    g = d.groupby("donor")["MGLL"].agg(n="size", pos=lambda x: int((x > 0).sum()))
    g["neg"] = g["n"] - g["pos"]
    keep = sorted(g.index[(g["pos"] >= min_cells) & (g["neg"] >= min_cells)])
    d = d[d["donor"].isin(keep)].reset_index(drop=True)
    umi = d["total_umi"].to_numpy(float)
    E = np.log1p(d[genes].to_numpy(float) / np.maximum(umi, 1)[:, None] * 1e4)
    mg = d["MGLL"].to_numpy(float)

    per_donor_pos, per_donor_neg, per_donor_diff = [], [], []
    for donor in keep:
        idx = np.flatnonzero(d["donor"].to_numpy() == donor)
        u = umi[idx]; m = mg[idx] > 0; e = E[idx]
        edges = np.quantile(u, np.linspace(0, 1, nbin + 1))
        b = np.clip(np.searchsorted(edges, u, side="right") - 1, 0, nbin - 1)
        mp, mn, w = [], [], []
        for k in range(nbin):
            pi = np.flatnonzero((b == k) & m); ni = np.flatnonzero((b == k) & ~m)
            mk = min(len(pi), len(ni))
            if mk == 0:
                continue
            pi = rng.choice(pi, mk, replace=False); ni = rng.choice(ni, mk, replace=False)
            mp.append(e[pi].mean(0)); mn.append(e[ni].mean(0)); w.append(mk)
        w = np.asarray(w, float); w = w / w.sum()
        mp = np.asarray(mp).T @ w; mn = np.asarray(mn).T @ w
        per_donor_pos.append(mp); per_donor_neg.append(mn); per_donor_diff.append(mp - mn)

    P = np.asarray(per_donor_pos); N = np.asarray(per_donor_neg); D = np.asarray(per_donor_diff)
    n_don = len(keep)
    rows = []
    for j, gene in enumerate(genes):
        dd = D[:, j]
        hl, lo, hi = hl_walsh(dd)
        rows.append(dict(gene=gene, n_donors=n_don, mean_pos=P[:, j].mean(), mean_neg=N[:, j].mean(),
                         mean_diff=dd.mean(), hl_diff=hl, ci_low=lo, ci_high=hi,
                         p_wilcox=wilcoxon_p(dd), n_pos_donors=int((dd > 0).sum()),
                         pct_pos_donors=100.0 * (dd > 0).sum() / n_don))
    out = pd.DataFrame(rows)
    out["fdr_drg18"] = bh_fdr(out["p_wilcox"].to_numpy())
    # 多 seed 敏感度（仅 mean_diff 相关性/MAE 用）
    out.attrs["min_cells"] = min_cells; out.attrs["nbin"] = nbin; out.attrs["seed"] = seed
    out.attrs["donors_kept"] = keep
    return out


def compare(out, arc, tag):
    a = arc.set_index("gene"); b = out.set_index("gene").reindex(a.index)
    res = {"cohort": tag, "genes_compared": int(len(a))}
    for col in ["mean_pos", "mean_neg", "mean_diff", "hl_diff", "ci_low", "ci_high", "p_wilcox"]:
        x = b[col].to_numpy(float); y = a[col].to_numpy(float)
        res[col] = {"pearson_r": float(np.corrcoef(x, y)[0, 1]), "spearman_r": float(pd.Series(x).corr(pd.Series(y), method="spearman")),
                    "mae": float(np.abs(x - y).mean()), "max_abs_diff": float(np.abs(x - y).max())}
    res["n_pos_donors_equal"] = int((b["n_pos_donors"].to_numpy() == a["n_pos_donors"].to_numpy()).sum())
    res["sign_mean_diff_agree"] = int((np.sign(b["mean_diff"]) == np.sign(a["mean_diff"])).sum())
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m12-dir", default="upstream_repro_20261223/out/M12_gradient")
    ap.add_argument("--arc-dir", default=r"C:\Users\18465\Documents\ChatGPT\吸烟与MASLD 2\复核02\逐图归档\数据和历史输出")
    ap.add_argument("--min-cells", type=int, default=30)
    ap.add_argument("--nbin", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261223)
    ap.add_argument("--nseeds", type=int, default=0, help="额外随机种子的 mean_diff 敏感度（0=不做）")
    args = ap.parse_args()

    files = {"GSE289173": ("gse289173_cell_gradient_counts.tsv.gz", "00824_GSE289173_DRG18_MGLL_gradient.tsv"),
             "GSE202379": ("gse202379_cell_gradient_counts.tsv.gz", "00820_GSE202379_DRG18_MGLL_gradient.tsv")}
    comp = {}
    for tag, (fn, afn) in files.items():
        df = pd.read_csv(os.path.join(args.m12_dir, fn), sep="\t")
        genes = [c for c in df.columns if c not in ("cell", "donor", "total_umi", "MGLL")]
        out = match_one_cohort(df, genes, min_cells=args.min_cells, nbin=args.nbin, seed=args.seed)
        out.to_csv(os.path.join(args.m12_dir, f"TS34_rebuilt_{tag}.tsv"), sep="\t", index=False)
        print(f"[{tag}] donors kept={out.n_donors.iloc[0]} genes={len(out)}")
        if args.nseeds:
            ds = []
            for s in range(1, args.nseeds + 1):
                o2 = match_one_cohort(df, genes, min_cells=args.min_cells, nbin=args.nbin, seed=s)
                ds.append(o2["mean_diff"].to_numpy())
            print(f"  seed sensitivity: max abs spread of mean_diff = {np.max(np.ptp(np.vstack(ds), axis=0)):.6f}")
        apath = os.path.join(args.arc_dir, afn)
        if os.path.exists(apath):
            arc = pd.read_csv(apath, sep="\t")
            r = compare(out, arc, tag)
            r["donors_kept"] = int(out.n_donors.iloc[0]); r["archive_n_donors"] = int(arc.n_donors.iloc[0])
            r["n_genes_archive"] = int(len(arc)); r["fdr_all_recomputed"] = False
            comp[tag] = r
            print("  compare: r(mean_diff)=%.4f MAE(mean_diff)=%.4f r(mean_pos)=%.4f r(mean_neg)=%.4f npos_equal=%d/%d" % (
                r["mean_diff"]["pearson_r"], r["mean_diff"]["mae"], r["mean_pos"]["pearson_r"],
                r["mean_neg"]["pearson_r"], r["n_pos_donors_equal"], len(out)))
        else:
            print("  archive not found:", apath)
    if comp:
        with open(os.path.join(args.m12_dir, "G_M12_1_compare_to_archive.json"), "w", encoding="utf-8") as f:
            json.dump({"method": {"expr": "log1p(count/total_umi*1e4)", "min_cells_per_arm": args.min_cells,
                                   "nbin": args.nbin, "seed": args.seed,
                                   "note": "operation-level reconstruction; original matching code not archived"},
                        "params": vars(args), "compare": comp}, f, ensure_ascii=False, indent=2)
        print("wrote G_M12_1_compare_to_archive.json")


if __name__ == "__main__":
    main()
