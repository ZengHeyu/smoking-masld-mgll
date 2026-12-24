# -*- coding: utf-8 -*-
"""FS18 / Batch3_S16: STRING v12.5 三基因子网 PageRank 节点移除 TVD（chunked + full 两套）。

来源：4.8_STRING复核包_20261126 包的 S1b/S1c 逻辑（7 基因版），
按 Batch3_S16_STRING_3基因_分块与全量节点移除汇总.tsv 的规格改为三基因：
  seeds = CHRNB1, MGLL, USP30
  nodes = seeds ∪ 每种子 interaction_partners(limit=60) score 前 40 的伙伴
  chunked: nodes 按字母序每 40 个一组分别 network(required_score=400) 后合并（会漏跨块边）
  full   : 全部 nodes 一次 network(required_score=400)
  移除孤立点后建图；PageRank(alpha=0.85, weight=score)；TVD = 0.5*Σ|p−q|
  对照：度匹配 ±1 → ±2 → 度数最接近的前 N（N=全部非种子节点，chunked 114 / full 120）
  emp_p = (#ctrl ≥ target + 1)/(n_ctrl+1)；Bonferroni ×3

运行：python3 01_string_tvd.py --outdir ../../out/M8_TVD
需要：numpy pandas networkx；网络请求走 string-db.org/api/tsv/（v12.5）。
"""
import argparse
import json
import os
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
import networkx as nx

API = "https://string-db.org/api/tsv/"
SEEDS = ["CHRNB1", "MGLL", "USP30"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__)))), "out", "M8_TVD"))
    args = ap.parse_args()
    OD = args.outdir
    CD = os.path.join(OD, "cache")
    os.makedirs(CD, exist_ok=True)

    def fetch(endpoint, params, cache_key, use_cache=True):
        cf = os.path.join(CD, cache_key + ".tsv")
        if use_cache and os.path.exists(cf) and os.path.getsize(cf) > 0:
            return pd.read_csv(cf, sep="\t")
        url = API + endpoint + "?" + urllib.parse.urlencode(params)
        last = None
        for attempt in range(5):
            try:
                with urllib.request.urlopen(url, timeout=180) as r:
                    txt = r.read().decode("utf-8", "replace")
                break
            except Exception as e:  # noqa: BLE001
                last = e
                print("retry", endpoint, cache_key, e)
                time.sleep(3 + 3 * attempt)
        else:
            raise RuntimeError("STRING request failed: %s (%s)" % (cache_key, last))
        open(cf, "w", encoding="utf-8").write(txt)
        try:
            return pd.read_csv(cf, sep="\t")
        except pd.errors.EmptyDataError:
            return pd.DataFrame()

    ver = fetch("version", {"caller_identity": "dsh-masld"}, "string_version", use_cache=False)
    print(ver.to_string(index=False))
    ver.to_csv(os.path.join(OD, "string_version.csv"), index=False)

    # ---- nodes: seeds + top40 partners each ----
    parts = []
    for g in SEEDS:
        d = fetch("interaction_partners", {"identifiers": g, "species": 9606, "limit": 60,
                                           "caller_identity": "dsh-masld"}, "partners_" + g)
        d = d.rename(columns={"preferredName_A": "a", "preferredName_B": "b", "score": "score"})
        d = d[["a", "b", "score"]].copy()
        d["seed"] = g
        parts.append(d)
        print(g, "partners", len(d))
    partners = pd.concat(parts, ignore_index=True)
    nodes = set(SEEDS)
    for g in SEEDS:
        sub = partners[partners.seed == g].copy()
        sub["other"] = np.where(sub.a == g, sub.b, sub.a)
        nodes |= set(sub.sort_values("score", ascending=False).head(40).other)
    nodes = sorted(nodes)
    print("union nodes (before isolate removal):", len(nodes))

    def impact_fn(G, base_pr, node_set):
        def impact(g):
            if g not in G:
                return np.nan
            H = G.copy()
            H.remove_node(g)
            pr = nx.pagerank(H, weight="weight", alpha=0.85)
            common = [n for n in node_set if n != g]
            p = np.array([base_pr.get(n, 0.0) for n in common])
            q = np.array([pr.get(n, 0.0) for n in common])
            p = p / p.sum() if p.sum() > 0 else p
            q = q / q.sum() if q.sum() > 0 else q
            return float(0.5 * np.abs(p - q).sum())
        return impact

    def analyse(E, drop_isolates, mode, outprefix):
        G = nx.Graph()
        for _, r in E.iterrows():
            if G.has_edge(r.a, r.b):
                G[r.a][r.b]["weight"] = max(G[r.a][r.b]["weight"], float(r.score))
            else:
                G.add_edge(r.a, r.b, weight=float(r.score))
        if drop_isolates:
            G.remove_nodes_from([n for n in list(G.nodes) if G.degree(n) == 0])
        print(mode, "graph:", G.number_of_nodes(), "nodes", G.number_of_edges(), "edges")
        base_pr = nx.pagerank(G, weight="weight", alpha=0.85)
        node_set = sorted(G.nodes())
        deg = dict(G.degree())
        impact = impact_fn(G, base_pr, node_set)

        rows = []
        for g in SEEDS:
            if g not in G:
                print("WARN seed not in graph:", g)
                continue
            rows.append(dict(mode=mode, gene=g, degree=int(deg[g]), impact=impact(g)))
        max_n = len([n for n in G.nodes() if n not in SEEDS])
        ctrl_imp = {}
        for r in rows:
            dgr = r["degree"]
            pool = [n for n in G.nodes() if n not in SEEDS and abs(deg[n] - dgr) <= 1]
            rule = "pm1"
            if len(pool) < 30:
                pool = [n for n in G.nodes() if n not in SEEDS and abs(deg[n] - dgr) <= 2]
                rule = "pm2"
            if len(pool) < 30:
                pool = sorted([n for n in G.nodes() if n not in SEEDS],
                              key=lambda x: abs(deg[x] - dgr))[:max_n]
                rule = "nearest%d" % max_n
            imps = []
            for n in pool:
                if n not in ctrl_imp:
                    ctrl_imp[n] = impact(n)
                imps.append(ctrl_imp[n])
            imps = np.array(imps)
            r["n_ctrl"] = len(imps)
            r["ctrl_rule"] = rule
            r["ctrl_median"] = float(np.median(imps))
            r["ctrl_p95"] = float(np.percentile(imps, 95))
            r["ctrl_max"] = float(imps.max())
            r["emp_p"] = float((imps >= r["impact"]).sum() + 1) / (len(imps) + 1)
        out = pd.DataFrame(rows)
        out["impact_ratio"] = out["impact"] / out["ctrl_median"]
        out["p_bonf_3"] = np.minimum(1.0, out["emp_p"] * 3)
        out = out.sort_values("impact", ascending=False).reset_index(drop=True)
        out.insert(0, "rank", range(1, len(out) + 1))
        out.insert(1, "n_nodes", G.number_of_nodes())
        out.insert(2, "n_edges", G.number_of_edges())
        out.to_csv(os.path.join(OD, outprefix + "_node_removal.csv"), index=False)
        E.to_csv(os.path.join(OD, outprefix + "_edges.csv"), index=False)
        pd.DataFrame({"node": node_set, "degree": [deg[n] for n in node_set]}).to_csv(
            os.path.join(OD, outprefix + "_nodes.csv"), index=False)
        print(out.to_string(index=False))
        return out

    # ---- chunked (40 nodes per request) ----
    edges = []
    CH = 40
    for i in range(0, len(nodes), CH):
        chunk = nodes[i:i + CH]
        key = "edges3_%02d" % (i // CH)
        d = fetch("network", {"identifiers": "\r".join(chunk), "species": 9606,
                              "required_score": 400, "caller_identity": "dsh-masld"}, key)
        if d.empty:
            continue
        d = d.rename(columns={"preferredName_A": "a", "preferredName_B": "b", "score": "score"})
        edges.append(d[["a", "b", "score"]])
        time.sleep(0.6)
    Ec = pd.concat(edges, ignore_index=True).drop_duplicates()
    Ec = Ec[Ec.a != Ec.b].copy()
    Ec["a"] = Ec.a.astype(str)
    Ec["b"] = Ec.b.astype(str)
    out_c = analyse(Ec, True, "chunked", "chunked")

    # ---- full single request over all union nodes ----
    dfull = fetch("network", {"identifiers": "\r".join(nodes), "species": 9606,
                              "required_score": 400, "caller_identity": "dsh-masld"},
                  "edges3_full", use_cache=False)
    dfull = dfull.rename(columns={"preferredName_A": "a", "preferredName_B": "b", "score": "score"})
    Ef = dfull[["a", "b", "score"]].copy()
    Ef = Ef[Ef.a != Ef.b].drop_duplicates()
    Ef["a"] = Ef.a.astype(str)
    Ef["b"] = Ef.b.astype(str)
    out_f = analyse(Ef, False, "full", "full")

    out = pd.concat([out_c, out_f], ignore_index=True)
    out.to_csv(os.path.join(OD, "Batch3_S16_STRING_3基因_节点移除_TVD复算.tsv"), sep="\t", index=False)
    print("DONE", OD)


if __name__ == "__main__":
    main()
