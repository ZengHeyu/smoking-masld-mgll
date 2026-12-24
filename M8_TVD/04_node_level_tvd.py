# -*- coding: utf-8 -*-
"""G-M8-3 / FS18 / Batch3 S16: per-node PageRank-removal TVD tables.

The archived 01252/34288 tables only store the six summary rows (3 seeds x 2 modes).
This script re-derives, for every node g of both graphs (chunked 117 nodes / full 123 nodes),
the PageRank after removing g and the total-variation distance against the baseline:

    TVD(g) = 0.5 * sum_{n != g} | p_base(n)/sum_{n != g} p_base - p_{-g}(n) |

(the same impact definition as 01_string_tvd.py). Outputs:
  --out-dir/node_level_tvd.tsv.gz          one row per removed node (mode, gene, degree, is_seed, tvd, ...)
  --out-dir/node_level_pagerank_long.tsv.gz  removed_node x remaining_node: base_pr, post_pr, abs_delta
  --out-dir/node_level_tvd_summary.json    seed TVD vs archived impact + control stats
Uses only the cached edge tables chunked_edges.csv / full_edges.csv (so offline).
"""
import argparse
import gzip
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

SEEDS = ["CHRNB1", "MGLL", "USP30"]


def load_graph(path, drop_isolates):
    E = pd.read_csv(path)
    G = nx.Graph()
    for _, r in E.iterrows():
        if G.has_edge(r.a, r.b):
            G[r.a][r.b]["weight"] = max(G[r.a][r.b]["weight"], float(r.score))
        else:
            G.add_edge(r.a, r.b, weight=float(r.score))
    if drop_isolates:
        G.remove_nodes_from([n for n in list(G.nodes) if G.degree(n) == 0])
    return G


def tvd_from(pr_base, pr_post, nodes_left):
    p = np.array([pr_base.get(n, 0.0) for n in nodes_left])
    q = np.array([pr_post.get(n, 0.0) for n in nodes_left])
    p = p / p.sum() if p.sum() > 0 else p
    q = q / q.sum() if q.sum() > 0 else q
    return float(0.5 * np.abs(p - q).sum())


def analyse(mode, edgefile, drop_isolates):
    G = load_graph(edgefile, drop_isolates)
    base = nx.pagerank(G, weight="weight", alpha=0.85)
    node_set = sorted(G.nodes())
    deg = dict(G.degree())
    rows, long_rows = [], []
    for g in node_set:
        H = G.copy()
        H.remove_node(g)
        pr = nx.pagerank(H, weight="weight", alpha=0.85)
        left = [n for n in node_set if n != g]
        tv = tvd_from(base, pr, left)
        rows.append(dict(mode=mode, gene=g, degree=int(deg[g]), is_seed=g in SEEDS,
                         n_nodes=G.number_of_nodes(), n_edges=G.number_of_edges(), tvd=tv))
        for n in left:
            long_rows.append((g, n, base[n], pr.get(n, 0.0), abs(pr.get(n, 0.0) - base[n])))
    out = pd.DataFrame(rows).sort_values("tvd", ascending=False).reset_index(drop=True)
    out["tvd_rank"] = np.arange(1, len(out) + 1)
    long = pd.DataFrame(long_rows, columns=["removed_node", "node", "base_pr", "post_pr", "abs_delta"])
    long.insert(0, "mode", mode)
    return out, long


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tvd-dir", default="upstream_repro_20261223/out/M8_TVD")
    ap.add_argument("--arch-summary", default=None)
    ap.add_argument("--out-dir", default=None)
    a = ap.parse_args()
    d = Path(a.tvd_dir); od = Path(a.out_dir) if a.out_dir else d
    out_all, long_all = [], []
    for mode, ef, drop in [("chunked", d / "chunked_edges.csv", True), ("full", d / "full_edges.csv", False)]:
        o, l = analyse(mode, ef, drop)
        out_all.append(o); long_all.append(l)
        print(mode, "nodes", len(o), "edges", int(o.n_edges.iloc[0]))
    allr = pd.concat(out_all, ignore_index=True)
    allr.to_csv(od / "node_level_tvd.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.concat(long_all, ignore_index=True).to_csv(od / "node_level_pagerank_long.tsv.gz", sep="\t", index=False,
                                                  compression="gzip")
    summary = {"definition": "TVD(g)=0.5*sum_{n!=g}|p_base(n)/sum(p_base,n!=g) - p_-g(n)/sum(p_-g,n!=g)|, alpha=0.85, weight=score",
               "modes": {}}
    ok = True
    for mode in ["chunked", "full"]:
        sub = allr[allr["mode"] == mode]
        sd = sub[sub.is_seed].set_index("gene")["tvd"].reindex(SEEDS).to_dict()
        ctrl = sub[~sub.is_seed]["tvd"].to_numpy()
        info = {"n_nodes": int(len(sub)), "n_edges": int(sub.n_edges.iloc[0]),
                "seed_tvd": sd, "ctrl_median": float(np.median(ctrl)),
                "ctrl_p90": float(np.percentile(ctrl, 90)), "ctrl_max": float(ctrl.max()),
                "n_seeds_rank_top3": int((sub.is_seed).sum())}
        if a.arch_summary:
            arch = pd.read_csv(a.arch_summary, sep="\t")
            aa = arch[arch["mode"] == mode].set_index("gene")
            info["arch_impact_max_abs_delta"] = float(max(abs(sd[g] - aa.loc[g, "impact"]) for g in SEEDS))
            info["arch_all6_max_abs_delta"] = float(np.abs(arch.sort_values(["mode", "gene"])["impact"].to_numpy()
                                                             - allr[allr.is_seed].sort_values(["mode", "gene"])["tvd"].to_numpy()).max())
        summary["modes"][mode] = info
        print(mode, json.dumps(info, ensure_ascii=False))
    (od / "node_level_tvd_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print("DONE", od)


if __name__ == "__main__":
    main()
