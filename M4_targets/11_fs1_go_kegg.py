#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11_fs1_go_kegg.py — G-M4-6: 1543 个上调基因的 GO BP / KEGG 过表达富集 + FS1 标签逐项核对。

输入（data/M4_enrichment/inputs/，来自复核归档）:
  limma_A59.tsv, go-basic.obo, HUMAN-uniprot.gaf.gz, genes.tsv, links.tsv, pathways.tsv
逻辑与复核重建 `补充验证15/重建/FS1.py` 一致（OBO 祖先闭包、GAF 去 NOT/ND、KEGG 基因映射、
超几何上尾、BH）；口径: GO BP 与 KEGG 条目大小 10–300、hits>=1 的条目全部进入校正，取 BH 排序。

用法：
  python3 code/M4_targets/11_fs1_go_kegg.py <inputs_dir> <out_dir>
产出：out_dir/{GO_BP.tsv,KEGG.tsv,FS1_compare.tsv,FS1_summary.tsv}
"""
import csv
import functools
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control

INP = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/M4_enrichment/inputs")
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("out/M4_enrichment")
OUT.mkdir(parents=True, exist_ok=True)


def load_annotations(gene_universe):
    terms = {}
    for block in (INP / "go-basic.obo").read_text().split("\n[Term]\n")[1:]:
        term = defaultdict(list)
        for line in block.splitlines():
            if line.startswith("["):
                break
            key, sep, value = line.partition(": ")
            if sep:
                term[key].append(value)
        if term["id"] and term["namespace"] and "true" not in term["is_obsolete"]:
            terms[term["id"][0]] = term
    aliases = {alias: ident for ident, term in terms.items() for alias in term["alt_id"]}

    @functools.lru_cache(None)
    def ancestors(ident):
        if ident not in terms:
            return frozenset()
        term = terms[ident]
        lineage = {ident}
        parent_refs = term["is_a"] + [x.removeprefix("part_of ") for x in term["relationship"] if x.startswith("part_of ")]
        for val in parent_refs:
            parent = val.split()[0]
            if parent in terms and terms[parent]["namespace"] == term["namespace"]:
                lineage.update(ancestors(parent))
        return frozenset(lineage)

    sets = defaultdict(set)
    labels = {}
    with gzip.open(INP / "HUMAN-uniprot.gaf.gz", "rt") as source:
        for line in source:
            if line.startswith("!"):
                continue
            fields = line.rstrip("\n").split("\t")
            symbol, qualifier, ident, evidence, aspect = [fields[i] for i in (2, 3, 4, 6, 8)]
            if symbol not in gene_universe or "NOT" in qualifier.split("|") or evidence == "ND":
                continue
            for parent in ancestors(aliases.get(ident, ident)):
                if terms[parent]["namespace"][0] == "biological_process" and aspect == "P":
                    key = ("GO_BP", parent)
                    labels[key] = terms[parent]["name"][0]
                    sets[key].add(symbol)

    canonical = defaultdict(set)
    alternative = defaultdict(set)
    for ident, feature, position, description in csv.reader((INP / "genes.tsv").open(), delimiter="\t"):
        names, sep, _ = description.partition(";")
        if sep:
            primary, *synonyms = (x.strip() for x in names.split(","))
            canonical[primary].add(ident)
            for name in synonyms:
                alternative[name].add(ident)
    gene_map = {}
    for symbol in sorted(gene_universe):
        cands = canonical.get(symbol) or alternative.get(symbol, set())
        if len(cands) == 1:
            gene_map[symbol] = next(iter(cands))
    inverse = defaultdict(set)
    for symbol, ident in gene_map.items():
        inverse[ident].add(symbol)
    titles = {
        ident.removeprefix("path:"): title.removesuffix(" - Homo sapiens (human)")
        for ident, title in csv.reader((INP / "pathways.tsv").open(), delimiter="\t")
    }
    for gene, ident in csv.reader((INP / "links.tsv").open(), delimiter="\t"):
        ident = ident.removeprefix("path:")
        key = ("KEGG", ident)
        labels[key] = titles[ident]
        sets[key].update(inverse[gene])

    resources = {coll: set().union(*(v for (c, _), v in sets.items() if c == coll)) for coll in ("GO_BP", "KEGG")}
    return sets, labels, gene_map, resources


x = pd.read_table(INP / "limma_A59.tsv")
fg = set(x.loc[x.up, "gene"])
print("foreground up genes:", len(fg), flush=True)
sets, names, gene_map, bg = load_annotations(set(x.gene))
print("resources: GO_BP", len(bg["GO_BP"]), "KEGG", len(bg["KEGG"]), "mapped genes", len(gene_map), flush=True)

frames = {}
for c in ("GO_BP", "KEGG"):
    n = len(bg[c])
    k = len(fg & bg[c])
    rows = []
    for key, v in sets.items():
        if key[0] != c or not 10 <= len(v) <= 300:
            continue
        h = len(v & fg)
        rows.append([key[1], names[key], n, k, len(v), h, h * n / k / len(v), hypergeom.sf(h - 1, n, len(v), k)])
    z = pd.DataFrame(rows, columns=["id", "name", "N", "K", "size", "hits", "fold", "p"])
    z["BH"] = false_discovery_control(z.p)
    z = z.sort_values("BH").reset_index(drop=True)
    z.to_csv(OUT / f"{c}.tsv", sep="\t", index=False)
    frames[c] = z
    print(c, "N", n, "K", k, "tested", len(z), "BH<0.05", int((z.BH < .05).sum()), flush=True)

# 稿件 FS1 图上的标签（从 复核02/逐图归档/补充代码14/稿件快照/FS1.png 抄录）
claims = {
    "GO_BP": [
        ("zymosterol biosynthetic process", 9, 7.87e-04),
        ("zymosterol metabolic process", 9, 7.87e-04),
        ("cholesterol biosynthetic process", 12, 8.01e-04),
        ("secondary alcohol biosynthetic process", 12, 1.06e-03),
        ("sterol biosynthetic process", 12, 1.30e-03),
        ("alcohol biosynthetic process", 21, 1.30e-03),
        ("alcohol metabolic process", 45, 1.32e-03),
        ("steroid metabolic process", 37, 2.41e-03),
        ("defense response to virus", 39, 2.78e-03),
        ("steroid biosynthetic process", 18, 7.34e-03),
    ],
    "KEGG": [
        ("Steroid biosynthesis", 8, 1.78e-02),
        ("Natural killer cell mediated cytotoxicity", 24, 1.96e-02),
        ("Glycerolipid metabolism", 15, 1.96e-02),
        ("Biosynthesis of cofactors", 25, 1.96e-02),
        ("Terpenoid backbone biosynthesis", 8, 1.96e-02),
        ("Steroid hormone biosynthesis", 13, 1.96e-02),
        ("Alcoholism", 27, 1.96e-02),
        ("Neutrophil extracellular trap formation", 27, 2.13e-02),
        ("Bile secretion", 16, 3.60e-02),
    ],
}

rows = []
for c in ("GO_BP", "KEGG"):
    z = frames[c]
    top = z[z.BH < .05].head(20)
    for rank, (name, h, q) in enumerate(claims[c], 1):
        m = z[z.name.str.lower() == name.lower()]
        if len(m) == 0:
            rows.append([c, rank, name, h, q, "", "", "", "", "", "NOT_IN_RESULT"])
            continue
        r = m.iloc[0]
        rec = [c, rank, name, h, q, r["id"], int(r["hits"]), float(r["BH"]), float(r["p"]),
               int(np.where(z.id.values == r["id"])[0][0]) + 1, ""]
        rec[10] = "OK" if (int(r["hits"]) == h and abs(float(r["BH"]) - q) <= max(5e-6, 5e-3 * q)) else "CHECK"
        rows.append(rec)
    print("\n", c, "top15 by BH:")
    print(top[["name", "size", "hits", "fold", "p", "BH"]].to_string(index=False, max_colwidth=60))

cmp = pd.DataFrame(rows, columns=["collection", "claim_rank_fig", "claim_name", "claim_hits", "claim_BH_fig",
                                  "rebuilt_id", "rebuilt_hits", "rebuilt_BH", "rebuilt_p", "rebuilt_rank_BH", "verdict"])
cmp.to_csv(OUT / "FS1_compare.tsv", sep="\t", index=False)
print("\n", cmp.to_string(index=False, max_colwidth=50))

summary = []
for c in ("GO_BP", "KEGG"):
    z = frames[c]
    summary += [[f"{c}_tested", len(z)], [f"{c}_BH_lt_0.05", int((z.BH < .05).sum())],
                [f"{c}_claims", len(claims[c])], [f"{c}_claims_OK", int((cmp[cmp.collection == c].verdict == "OK").sum())]]
summary += [["go_gene_map", len(gene_map)], ["go_universe", len(bg["GO_BP"])], ["kegg_universe", len(bg["KEGG"])]]
pd.DataFrame(summary, columns=["metric", "value"]).to_csv(OUT / "FS1_summary.tsv", sep="\t", index=False)
print("\nDONE ->", OUT)
