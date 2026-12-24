#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M4 候选靶点池重建：ChEMBL_positive(24) ∪ SwissTargetPrediction(90) ∪ SEA(25) → 117。

只依赖 Python 标准库。输入为 fig3 工作台归档的三库名单与 59 例 limma 全表。
输出：117 候选明细、推导步骤计数、7 基因交集、四流程通过 4 基因、主集 3 基因。

用法：
  python 03_candidate_pool.py \
    --targets-dir  <fig3输入目录含 ChEMBL_positive_HGNC.tsv/SwissTargetPrediction.txt/SEA.txt> \
    --deg          <all59.txt> \
    --fourways     <24903_targets13_fourways.csv> \
    --outdir       <输出目录>
缺省路径指向本机 DSH 工作区的归档输入。
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

DSH = Path(__file__).resolve().parents[3]


def read_lines(path):
    out, seen = [], set()
    with open(path, encoding="utf-8-sig") as f:
        for line in f:
            g = line.strip().strip('"').strip()
            if g and g not in seen:
                seen.add(g)
                out.append(g)
    return out


def as_bool(v):
    return str(v).strip().lower() == "true"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets-dir", default=str(DSH / "_vector_work_20261218" / "build" / "workbench" / "inputs" / "fig3"))
    ap.add_argument("--deg", default=str(DSH / "Rwork" / "repro" / "v2" / "01_bulk" / "legacy59" / "all59.txt"))
    ap.add_argument("--fourways", default=str(DSH / "Rwork" / "repro" / "v2" / "01_bulk" / "legacy59" / "targets13_fourways.csv"))
    ap.add_argument("--outdir", default=str(Path(__file__).resolve().parents[2] / "out" / "M4_targets"))
    args = ap.parse_args()

    td, out = Path(args.targets_dir), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    # 1) 三库名单
    chembl_rows = list(csv.DictReader(open(td / "ChEMBL_positive_HGNC.tsv", encoding="utf-8-sig"), delimiter="\t"))
    chembl = [r["gene"].strip() for r in chembl_rows if r.get("gene")]
    swiss = read_lines(td / "SwissTargetPrediction.txt")
    sea = read_lines(td / "SEA.txt")
    cset, sset, eset = set(chembl), set(swiss), set(sea)
    union = cset | sset | eset

    # 2) 59 例 limma 全表（同 04651/fig3.py 口径：logFC>=0.25 且 adj.P<0.05）
    deg = {}
    with open(args.deg, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            deg[r["id"].strip()] = (float(r["logFC"]), float(r["adj.P.Val"]))
    up = {g for g, (l, q) in deg.items() if l >= 0.25 and q < 0.05}
    dn = {g for g, (l, q) in deg.items() if l <= -0.25 and q < 0.05}
    sig = up | dn
    overlap = union & up
    detected = union & set(deg)

    # 3) 四流程（58/59 × limma/原始芯片）通过表
    fourways_p = Path(args.fourways)
    four_all = set()   # 四项全通过
    four = set()       # 四项全通过 ∩ 7 基因上调交集
    main3 = []
    if fourways_p.exists():
        rows = list(csv.DictReader(open(fourways_p, encoding="utf-8-sig")))
        for r in rows:
            g = r["gene"].strip()
            if as_bool(r["leg58_pass"]) and as_bool(r["leg59_pass"]) and as_bool(r["raw58_pass"]) and as_bool(r["raw59_pass"]):
                four_all.add(g)
        four = four_all & overlap
        main3 = sorted(four - {"HTR2B"})

    # ---- assert 与 2026-12-22/23 复核一致 ----
    assert len(cset) == 24 and len(sset) == 90 and len(eset) == 25, (len(cset), len(sset), len(eset))
    assert len(union) == 117, len(union)
    assert len(overlap) == 7, sorted(overlap)
    assert len(detected) == 113, len(detected)
    assert len(sig) == 2529 and len(up) == 1543 and len(dn) == 986, (len(sig), len(up), len(dn))
    if fourways_p.exists():
        assert four_all == {"CASP1", "CHRNB1", "HTR2B", "USP30", "MGLL"}, sorted(four_all)
        assert four == {"CHRNB1", "MGLL", "USP30", "HTR2B"}, sorted(four)
        assert main3 == ["CHRNB1", "MGLL", "USP30"], main3

    # ---- 写输出 ----
    with open(out / "候选池_三库合并_117.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene", "in_ChEMBL_positive", "in_SwissTargetPrediction", "in_SEA", "n_db_hits",
                    "in_59case_DEG_matrix", "is_UP_logFC_ge_0.25_FDR_lt_0.05", "logFC", "FDR",
                    "four_workflow_pass"])
        for g in sorted(union):
            l, q = deg.get(g, ("", ""))
            w.writerow([g, g in cset, g in sset, g in eset,
                        int(g in cset) + int(g in sset) + int(g in eset),
                        g in deg, g in overlap,
                        f"{l:.6f}" if l != "" else "", f"{q:.6e}" if q != "" else "", g in four])

    with open(out / "候选池推导步骤.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["step", "definition", "n"])
        w.writerow(["ChEMBL_positive_HGNC", "ChEMBL3母体+6盐型，4条清洗规则后人源HGNC阳性靶点", len(cset)])
        w.writerow(["SwissTargetPrediction", "官方预测名单去重", len(sset)])
        w.writerow(["SEA", "SEA 名单去重", len(eset)])
        w.writerow(["union", "三库取并集", len(union)])
        w.writerow(["detected_in_59case_matrix", "union ∩ 59例 limma 矩阵基因", len(detected)])
        w.writerow(["up_in_59case", "union ∩ (logFC>=0.25 且 FDR<0.05)", len(overlap)])
        w.writerow(["four_workflow_pass_all", "四流程(58/59×limma/原始芯片)全通过", len(four_all)])
        w.writerow(["four_workflow_pass_in_overlap7", "四流程全通过 ∩ 7 基因上调候选", len(four)])
        w.writerow(["main3", "四流程通过且去 HTR2B（仅敏感性）、固定主集", len(main3)])

    with open(out / "七基因交集.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene", "logFC", "FDR", "four_workflow_pass", "in_main3"])
        for g in sorted(overlap, key=lambda x: -deg[x][0]):
            w.writerow([g, f"{deg[g][0]:.6f}", f"{deg[g][1]:.6e}", g in four, g in main3])

    with open(out / "主集合_三基因.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(main3) + "\n")

    prov = {
        "inputs": {
            "ChEMBL_positive_HGNC.tsv": {"sha256": sha256(td / "ChEMBL_positive_HGNC.tsv"), "n": len(cset)},
            "SwissTargetPrediction.txt": {"sha256": sha256(td / "SwissTargetPrediction.txt"), "n": len(sset)},
            "SEA.txt": {"sha256": sha256(td / "SEA.txt"), "n": len(eset)},
            "all59.txt": {"sha256": sha256(args.deg)},
            "targets13_fourways.csv": {"sha256": sha256(fourways_p)} if fourways_p.exists() else None,
        },
        "counts": {"union": len(union), "overlap_up": len(overlap), "detected": len(detected),
                   "DEG_sig": len(sig), "up": len(up), "down": len(dn),
                   "four_all": sorted(four_all), "four": sorted(four), "main3": main3},
        "overlap_genes": sorted(overlap),
        "notes": "union 与 fig3.py 第92-98行、补充验证16/靶点/out 一致；limma 阈值用 >=0.25，得 2529 DEG；"
                 "投稿图为 2528 (1543↑/985↓)，差异见 G-M4-1。",
    }
    json.dump(prov, open(out / "provenance.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    print(json.dumps(prov["counts"], ensure_ascii=False))
    print("overlap:", sorted(overlap))
    print("out:", out)


if __name__ == "__main__":
    main()
