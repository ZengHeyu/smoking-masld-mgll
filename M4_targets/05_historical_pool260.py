# -*- coding: utf-8 -*-
"""G-M4-4: independently rebuild the historical 260-gene nicotine target pool and
the 13/3-gene up-regulated intersections from the archived 补充验证16 inputs.

Historical chain (4738.R): three lists -> union (260) -> intersect with up DEGs
at |logFC|>0.25 (and >0.585 sensitivity) & adj.P.Val<0.05.

Usage:
  python3 05_historical_pool260.py --inp data/M4_targets/hist260 --out out/M4_targets_hist260
"""
import argparse
import csv
import json
import math
from pathlib import Path


def read_genes(p):
    out, seen = [], set()
    for line in Path(p).read_text(encoding="utf-8", errors="replace").splitlines():
        g = line.strip().strip('"').strip()
        if g and g not in seen:
            seen.add(g)
            out.append(g)
    return out


def read_diff(p):
    rows = []
    with open(p, encoding="utf-8", errors="replace", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inp", default="data/M4_targets/hist260")
    ap.add_argument("--out", default="out/M4_targets_hist260")
    a = ap.parse_args()
    inp, out = Path(a.inp), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    ch = read_genes(inp / "ChEMBL.txt")
    sea = read_genes(inp / "SEA.txt")
    sw = read_genes(inp / "SwissTargetPrediction.txt")
    comp = list(dict.fromkeys(ch + sea + sw))

    counts = {"ChEMBL": len(ch), "SEA": len(sea), "SwissTargetPrediction": len(sw), "Union": len(comp)}
    with open(inp / "arch11_target_counts.csv", encoding="utf-8") as f:
        arch_counts = {r["database"]: int(r["n"]) for r in csv.DictReader(f)}
    match_counts = counts == arch_counts

    (out / "12_Compound.txt").write_text("\n".join(comp) + "\n", encoding="utf-8", newline="\n")
    arch_comp = set(read_genes(inp / "arch12_Compound_orig.txt"))
    match_comp = set(comp) == arch_comp

    summary = {
        "counts": counts,
        "arch_counts": arch_counts,
        "counts_match": match_counts,
        "union_matches_original_Compound": match_comp,
        "union_missing_vs_archive": sorted(arch_comp - set(comp))[:20],
        "union_extra_vs_archive": sorted(set(comp) - arch_comp)[:20],
    }

    res = {}
    for thr, tag in ((0.25, "t025"), (0.585, "t0585")):
        rows = read_diff(inp / f"step10_{tag}_all.txt")
        sig = []
        for r in rows:
            try:
                lfc = float(r["logFC"]); fdr = float(r["adj.P.Val"])
            except (TypeError, ValueError):
                continue
            if math.isnan(lfc) or math.isnan(fdr):
                continue
            if abs(lfc) > thr and fdr < 0.05:
                sig.append((r["id"], lfc, fdr))
        up = [g for g, l, q in sig if l > 0]
        dn = [g for g, l, q in sig if l < 0]
        inter_up = [g for g in up if g in set(comp)]
        inter_dn = [g for g in dn if g in set(comp)]
        res[tag] = dict(DEG=len(sig), up=len(up), down=len(dn),
                        hit_up=len(inter_up), hit_dn=len(inter_dn),
                        hit=len(set(inter_up) | set(inter_dn)))
        lfc = {g: l for g, l, q in sig}; fdr = {g: q for g, l, q in sig}
        with open(out / f"13_interGenes_{tag}.csv", "w", encoding="utf-8", newline="\n") as f:
            w = csv.writer(f)
            w.writerow(["gene", "logFC", "fdr"])
            for g in inter_up:
                w.writerow([g, repr(lfc[g]), repr(fdr[g])])

    # compare with archive
    with open(inp / "arch14_threshold_sensitivity.csv", encoding="utf-8") as f:
        arch14 = list(csv.DictReader(f))
    arch14d = {r["threshold"]: r for r in arch14}
    cmp14 = {}
    for thr, tag in ((0.25, "t025"), (0.585, "t0585")):
        a = arch14d[str(thr)]
        cmp14[str(thr)] = {
            "arch": {k: int(a[k]) for k in ("DEG", "up", "down", "targets_hit")},
            "rebuilt": {k: res[tag][k] for k in ("DEG", "up", "down") } | {"targets_hit": res[tag]["hit_up"], "hit_down_incl": res[tag]["hit_dn"]},
        }
    summary["threshold_sensitivity"] = cmp14
    # gene-level compare with arch 13 csv
    for tag in ("t025", "t0585"):
        arch_g = set()
        with open(inp / f"arch13_interGenes_{tag}.csv", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                arch_g.add(r["gene"])
        mine = set()
        for line in (out / f"13_interGenes_{tag}.csv").read_text(encoding="utf-8").splitlines()[1:]:
            mine.add(line.split(",")[0])
        summary[f"genes_{tag}_match"] = (arch_g == mine)
        summary[f"genes_{tag}_missing_vs_arch"] = sorted(arch_g - mine)
        summary[f"genes_{tag}_extra_vs_arch"] = sorted(mine - arch_g)

    with open(out / "G_M4_4_historical_pool260_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1))

    checks = [match_counts, match_comp, summary["genes_t025_match"], summary["genes_t0585_match"]]
    print("ALL_CHECKS_PASS =", all(checks))


if __name__ == "__main__":
    main()
