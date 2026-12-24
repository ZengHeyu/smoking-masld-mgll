#!/usr/bin/env python3
"""M5 S13 数据集: 为 3 基因/4 基因 XGBoost 重建确定三个队列的样本与标签。

- Discovery 59 : 取自 legacy59 merge.normalize.59.txt 列名 与 Discovery_z.tsv 的 sample/label
- GSE33814 25 : 取 GSE33814_series_matrix.txt.gz 中 diagnosis == normal / steatohepatitis 的 25 例
                (排除 19 例 steatosis)；label: steatohepatitis=1, normal=0
- GSE48452 32 : 直接取 dcy 图4 输入的 GSE48452_z.tsv sample/label
输出: data/M5_ml/s13/s13_samples.csv, s13_label_summary.csv
"""
import gzip
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WS = os.path.abspath(os.path.join(ROOT, ".."))


def read_series_matrix(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        lines = f.read().splitlines()
    gsm, diag = None, None
    for l in lines:
        if l.startswith("!Sample_geo_accession"):
            gsm = [x.strip('"') for x in l.split("\t")[1:]]
        if l.startswith("!Sample_characteristics_ch1") and "diagnosis:" in l:
            diag = [x.strip('"').split("diagnosis:")[-1].strip() for x in l.split("\t")[1:]]
    assert gsm and diag and len(gsm) == len(diag), (len(gsm or []), len(diag or []))
    return pd.DataFrame({"sample": gsm, "diagnosis": diag})


def main():
    inputs = os.path.join(ROOT, "data", "M5_ml", "inputs")
    outdir = os.path.join(ROOT, "data", "M5_ml", "s13")
    os.makedirs(outdir, exist_ok=True)

    disc = pd.read_csv(os.path.join(inputs, "Discovery_z.tsv"), sep="\t")
    g338 = read_series_matrix(os.path.join(WS, "GSE33814_series_matrix.txt.gz"))
    g338 = g338[g338["diagnosis"].isin(["normal", "steatohepatitis"])].copy()
    g338["label"] = (g338["diagnosis"] == "steatohepatitis").astype(int)
    g484 = pd.read_csv(os.path.join(inputs, "GSE48452_z.tsv"), sep="\t")

    parts = []
    for name, d in [("Discovery", disc), ("GSE33814", g338), ("GSE48452", g484)]:
        parts.append(pd.DataFrame({"cohort": name, "sample": d["sample"].astype(str), "label": d["label"].astype(int)}))
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(os.path.join(outdir, "s13_samples.csv"), index=False)
    summ = out.groupby("cohort")["label"].agg(n="size", n_case="sum").reset_index()
    summ["n_control"] = summ["n"] - summ["n_case"]
    summ.to_csv(os.path.join(outdir, "s13_label_summary.csv"), index=False)
    print(summ.to_string(index=False))
    print("saved", os.path.join(outdir, "s13_samples.csv"))


if __name__ == "__main__":
    main()
