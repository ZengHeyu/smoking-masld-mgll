# M5-2 compare: our re-run 13_models68.R output vs (a) dcy archived recomputed_auc.tsv (99 models)
# and (b) manuscript spec table 32727_68_models_auc.tsv (68 named models, 6 cohorts + Ext5_Mean).
# Usage: python 14_compare68.py
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
INP = ROOT / "data" / "M5_ml" / "inputs"
OUT = ROOT / "out" / "M5_ml" / "68models"
RES = OUT / "results"

ours = pd.read_csv(RES / "recomputed_auc.tsv", sep="\t")
arch = pd.read_csv(INP / "recomputed_auc.tsv", sep="\t")
print("ours:", ours.shape, "arch:", arch.shape)
assert set(ours.columns) == set(arch.columns), (ours.columns, arch.columns)

m = ours.merge(arch, on=["model", "cohort"], suffixes=("_our", "_arch"))
print("matched model-cohort rows:", len(m), "of", len(ours), "/", len(arch))
for c in ["auc", "ci_low", "ci_high", "p_mwu"]:
    d = (m[f"{c}_our"] - m[f"{c}_arch"]).abs()
    print(f"{c}: max_abs_diff={d.max():.6g}  n_diff>1e-6: {(d > 1e-6).sum()}")
b = m.dropna(subset=["boot_low_arch", "boot_high_arch"])
for c in ["boot_low", "boot_high"]:
    d = (b[f"{c}_our"] - b[f"{c}_arch"]).abs()
    print(f"{c}: n={len(b)} max_abs_diff={d.max():.6g} n_diff>1e-6: {(d > 1e-6).sum()}")

worst = m.assign(diff=(m.auc_our - m.auc_arch).abs()).sort_values("diff", ascending=False).head(15)
print("\nWorst AUC rows vs dcy archived recomputed_auc:")
print(worst[["model", "cohort", "auc_our", "auc_arch", "diff"]].to_string(index=False))
m.assign(diff=(m.auc_our - m.auc_arch).abs()).to_csv(OUT / "compare_vs_archived_recomputed.csv", index=False)

# ---- vs manuscript 68-model table ----
spec = pd.read_csv(INP / "spec_68models.tsv", sep="\t")
cohorts = ["Discovery", "GSE126848", "GSE130970", "GSE162694", "GSE48452", "GSE260666"]
long = spec.melt(id_vars=["Model", "Selector", "Classifier", "N_Genes", "Genes"], value_vars=cohorts,
                 var_name="cohort", value_name="auc_manuscript")
ours68 = ours[ours.model.isin(spec.Model)]
mm = long.merge(ours68, left_on=["Model", "cohort"], right_on=["model", "cohort"], how="left")
mm["diff"] = mm.auc - mm.auc_manuscript
print("\nvs manuscript 68-model table: rows=", len(mm), " unmatched=", mm.auc.isna().sum())
print("AUC max_abs_diff:", mm["diff"].abs().max(), " median_abs_diff:", mm["diff"].abs().median(),
      " n_diff<=1e-6:", (mm["diff"].abs() <= 1e-6).sum(), "/", len(mm))
print("\nTop 20 closest:")
print(mm.reindex(mm["diff"].abs().sort_values().index).head(20)[["Model", "cohort", "auc_manuscript", "auc", "diff"]].to_string(index=False))
print("\nTop 20 farthest:")
print(mm.reindex(mm["diff"].abs().sort_values(ascending=False).index).head(20)[["Model", "cohort", "auc_manuscript", "auc", "diff"]].to_string(index=False))
mm.to_csv(OUT / "compare_vs_manuscript_68models_long.csv", index=False)
per_model = mm.groupby("Model")["diff"].apply(lambda s: s.abs().max()).sort_values()
per_model.to_csv(OUT / "compare_vs_manuscript_68models_per_model.csv")
print("\nmodels with all 6 cohort AUC within 1e-4:", (per_model <= 1e-4).sum(), "of", len(per_model))
print("worst models:")
print(per_model.tail(12).to_string())

# Ext5 mean
ext = ours[ours.model.isin(spec.Model) & ours.cohort.isin(cohorts[1:])].groupby("model")["auc"].mean()
sp = spec.set_index("Model")["Ext5_Mean"]
e = pd.DataFrame({"Ext5_mean_ours": ext, "Ext5_Mean_manuscript": sp}); e["diff"] = e.Ext5_mean_ours - e.Ext5_Mean_manuscript
print("\nExt5 mean: max_abs_diff", e["diff"].abs().max(), "median", e["diff"].abs().median())
e.to_csv(OUT / "compare_vs_manuscript_Ext5mean.csv")

# summary
with open(OUT / "compare_summary.txt", "w", encoding="utf-8") as f:
    f.write(f"ours shape={ours.shape}, archived shape={arch.shape}\n")
    f.write(f"matched rows={len(m)}\n")
    for c in ["auc", "ci_low", "ci_high", "p_mwu"]:
        f.write(f"{c}: max_abs_diff={(m[c + '_our'] - m[c + '_arch']).abs().max():.6g}\n")
    f.write(f"vs manuscript 68x6: max_abs_diff={mm['diff'].abs().max():.6g}, median={mm['diff'].abs().median():.6g}, exact<=1e-6={(mm['diff'].abs() <= 1e-6).sum()}/{len(mm)}\n")
    f.write(f"per-model max<=1e-4: {(per_model <= 1e-4).sum()}/{len(per_model)}\n")
    f.write(f"Ext5 mean max_abs_diff={e['diff'].abs().max():.6g}\n")
print("\nwrote", OUT / "compare_summary.txt")
