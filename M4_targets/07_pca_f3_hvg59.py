#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
G-M4-7 / F3A-B: 59 例肝芯片（GSE63067 16 + GSE89632 43）ComBat 校正前后 top-50 HVG PCA 复查.
忠实移植归档 03932_fig3.py 的 PCA 段（同一 top50、同一 svd 口径、同一 ddof=1 方差）。

输入:
  --legacy59  含 merge.normalize.59.txt（ComBat 后 59 列）与 GSE89632.normalize.txt（43 样本版本）
  --gse63067  16 样本版本 GSE63067.normalize.txt
  --audit     归档 Fig3_recomputed_audit.json（可选，给数值对照目标）
输出 (--outdir):
  F3_pca_hvg50_rebuild.json / F3_pca_hvg50_summary.txt / F3_pca_hvg50_scores.tsv
"""
import argparse, json, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--legacy59", default="Rwork/repro/v2/01_bulk/legacy59")
ap.add_argument("--gse63067", default="Rwork/repro/v2/01_bulk/step8/GSE63067.normalize.txt")
ap.add_argument("--audit", default="hpc_full_pack_20261216/workbench/outputs/Fig3_recomputed_audit.json")
ap.add_argument("--outdir", default="upstream_repro_20261223/out/M4_pca")
ap.add_argument("--tol", type=float, default=2e-2)  # 归档脚本 assert atol=0.02
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)

corr = pd.read_csv(os.path.join(a.legacy59, "merge.normalize.59.txt"), sep="\t")
ga = pd.read_csv(a.gse63067, sep="\t").set_index("id")
gb = pd.read_csv(os.path.join(a.legacy59, "GSE89632.normalize.txt"), sep="\t").set_index("id")
common = [g for g in ga.index if g in set(gb.index)]
print("GSE63067.normalize", ga.shape, "| GSE89632.normalize", gb.shape, "| common", len(common),
      "| merge.normalize.59", corr.shape)
assert len(common) == len(corr) and set(common) == set(corr["geneNames"]), "common != corr geneNames"
unc = pd.concat([ga.loc[common], gb.loc[common]], axis=1)
unc.columns = ["GSE63067_" + x for x in ga.columns] + ["GSE89632_" + x for x in gb.columns]
samples = list(corr.columns[1:])
assert list(unc.columns) == samples and len(samples) == 59, (len(unc.columns), len(samples))
X = corr.set_index("geneNames").loc[common].to_numpy(float).T   # 59 x 16013, ComBat 后
U = unc[samples].to_numpy(float).T                              # 59 x 16013, 校正前

gene_var = X.var(axis=0, ddof=1)
order = np.argsort(-gene_var)
top50 = order[:50]
assert len(set(gene_var[top50])) == 50, "top50 variance ties"


def pca_scores(M):
    A = M[:, top50] - M[:, top50].mean(axis=0)
    u_, s_, vt_ = np.linalg.svd(A, full_matrices=False)
    ev = s_ ** 2
    ratio = ev / ev.sum() * 100
    return A @ vt_.T[:, :2], ratio


sc_after, ev_after = pca_scores(X)
sc_before, ev_before = pca_scores(U)
print("ev_before[:5] =", np.round(ev_before[:5], 4).tolist())
print("ev_after[:5]  =", np.round(ev_after[:5], 4).tolist())

out = {"hvg_selection": "top 50 by row variance of ComBat-corrected merge.normalize.59 (ddof=1), reused for pre-ComBat projection from U",
       "n_samples": len(samples), "n_common_genes": len(common),
       "n_GSE63067": int(sum(s.startswith("GSE63067_") for s in samples)),
       "n_GSE89632": int(sum(s.startswith("GSE89632_") for s in samples)),
       "top50_genes": [str(g) for g in corr.set_index("geneNames").loc[common].index[top50]],
       "before_explained_pct": [float(x) for x in ev_before[:5]],
       "after_explained_pct": [float(x) for x in ev_after[:5]],
       "manuscript_printed_pct": {"before": [71.1, 8.5], "after": [29.2, 19.7]}}
checks = {"assert_tol_atol_0.02": a.tol}

# 与归档 audit（同脚本口径的重算记录）对照
if os.path.exists(a.audit):
    ad = json.load(open(a.audit, encoding="utf-8"))["pca"]
    for key, ours in (("before_explained_pct", ev_before), ("after_explained_pct", ev_after)):
        ref = np.array(ad[key]); got = np.array(ours[:len(ref)])
        out["audit_compare_" + key] = {"ours": got.tolist(), "archived": ref.tolist(),
                                       "max_abs_diff": float(np.max(np.abs(got - ref))),
                                       "allclose_atol": bool(np.allclose(got, ref, atol=a.tol))}
else:
    out["audit_compare"] = "audit file not found: " + a.audit

# 与稿件图示值对照（1 位小数）
before_ms = np.array([71.1, 8.5]); after_ms = np.array([29.2, 19.7])
out["vs_manuscript_before"] = {"ours_2dp": np.round(ev_before[:2], 2).tolist(), "printed": before_ms.tolist(),
                               "round_1dp": np.round(ev_before[:2], 1).tolist(),
                               "match_1dp": bool(np.all(np.round(ev_before[:2], 1) == before_ms))}
out["vs_manuscript_after"] = {"ours_2dp": np.round(ev_after[:2], 2).tolist(), "printed": after_ms.tolist(),
                              "round_1dp": np.round(ev_after[:2], 1).tolist(),
                              "match_1dp": bool(np.all(np.round(ev_after[:2], 1) == after_ms))}

ok = all(out.get("audit_compare_" + k, {}).get("allclose_atol", True) for k in ("before_explained_pct", "after_explained_pct"))
out["ALL_CHECKS_PASS"] = bool(ok)
with open(os.path.join(a.outdir, "F3_pca_hvg50_rebuild.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)

sc = pd.DataFrame({"sample": samples, "cohort": [s.split("_")[0] for s in samples],
                   "PC1_before": sc_before[:, 0], "PC2_before": sc_before[:, 1],
                   "PC1_after": sc_after[:, 0], "PC2_after": sc_after[:, 1]})
sc.to_csv(os.path.join(a.outdir, "F3_pca_hvg50_scores.tsv"), sep="\t", index=False)

lines = [f"F3A/B 59-sample top-50 HVG PCA rebuild: n={len(samples)} (GSE63067 {out['n_GSE63067']}, GSE89632 {out['n_GSE89632']}), genes {len(common)}",
         "before %: " + ", ".join(f"{x:.4f}" for x in ev_before[:5]),
         "after  %: " + ", ".join(f"{x:.4f}" for x in ev_after[:5])]
for k in ("audit_compare_before_explained_pct", "audit_compare_after_explained_pct"):
    if k in out:
        lines.append(f"{k}: max|diff|={out[k]['max_abs_diff']:.3e} allclose(atol={a.tol})={out[k]['allclose_atol']}")
lines.append("vs manuscript: before %s -> %s match=%s | after %s -> %s match=%s" % (
    out["vs_manuscript_before"]["ours_2dp"], out["vs_manuscript_before"]["round_1dp"], out["vs_manuscript_before"]["match_1dp"],
    out["vs_manuscript_after"]["ours_2dp"], out["vs_manuscript_after"]["round_1dp"], out["vs_manuscript_after"]["match_1dp"]))
lines.append("ALL_CHECKS_PASS=%s" % ok)
txt = "\n".join(lines) + "\n"
open(os.path.join(a.outdir, "F3_pca_hvg50_summary.txt"), "w", encoding="utf-8").write(txt)
print(txt, end="")
# 另写一份 EV 值 4 位小数 TSV 便于核对
pd.DataFrame({"component": ["PC1", "PC2", "PC3", "PC4", "PC5"],
              "before_pct": ev_before[:5], "after_pct": ev_after[:5]}).to_csv(
    os.path.join(a.outdir, "F3_pca_hvg50_explained_variance.tsv"), sep="\t", index=False)
