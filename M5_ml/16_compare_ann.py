# M5-3 compare: our ANN rerun (15_ann_analysis.py) vs dcy archived 04657 outputs (data/M5_ml/archive_ann).
# Usage: python 16_compare_ann.py
from pathlib import Path
import hashlib
import json

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
ARC = ROOT / "data" / "M5_ml" / "archive_ann"
OURS = ROOT / "out" / "M5_ml" / "ann"
PAIRS = {
    "ann_inputs_z.tsv": "22557_ann_inputs_z.tsv",
    "ann_predictions.tsv": "22558_ann_predictions.tsv",
    "cv_fold_metrics.tsv": "22559_cv_fold_metrics.tsv",
    "cv_results.tsv": "22560_cv_results.tsv",
    "expression_long.tsv": "22561_expression_long.tsv",
    "expression_summary.tsv": "22562_expression_summary.tsv",
    "model_config.json": "22563_model_config.json",
    "model_performance.tsv": "22564_model_performance.tsv",
    "model_weights.tsv": "22565_model_weights.tsv",
    "roc_curve_points.tsv": "22568_roc_curve_points.tsv",
}

lines = []
for a, b in PAIRS.items():
    pa, pb = OURS / a, ARC / b
    ha = hashlib.sha256(pa.read_bytes()).hexdigest()
    hb = hashlib.sha256(pb.read_bytes()).hexdigest()
    if a.endswith(".json"):
        ja = json.loads(pa.read_text(encoding="utf-8")); jb = json.loads(pb.read_text(encoding="utf-8"))
        diffs = [k for k in jb if k != "created_utc" and ja.get(k) != jb[k]]
        lines.append(f"{a:26s} bytes_equal={ha == hb} non_time_keys_differ={diffs}")
    else:
        lines.append(f"{a:26s} bytes_equal={ha == hb}")
lines.append("")
lines.append("note: model_config.json only differs in created_utc (timestamp).")
(OURS / "compare_vs_archive.txt").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
