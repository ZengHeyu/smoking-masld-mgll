# -*- coding: utf-8 -*-
"""Validate out/M11_enrich/summary.tsv against archived 35671 / ORA_final.txt."""
from pathlib import Path
import pandas as pd
OUT = Path(__file__).resolve().parents[2] / "out" / "M11_enrich"
s = pd.read_table(OUT / "summary.tsv").set_index("metric")["value"]
checks = {
    "rows_26044": int(s["n_rows"]) == 26044,
    "both_26044": int(s["both"]) == 26044,
    "no_one_sided": int(s["left_only"]) == 0 and int(s["right_only"]) == 0,
    "scenarios_15": int(s["scenarios"]) == 15,
    "p_diff_le_1e-14": float(s["max_abs_diff_p"]) <= 1e-14,
    "q_diff_le_1e-14": float(s["max_abs_diff_q_BH_four_collections"]) <= 1e-14,
    "matched_p_diff_eq_0": float(s["max_abs_diff_matched_empirical_p"]) == 0.0,
    "matched_BH_diff_le_1e-14": float(s["max_abs_diff_matched_empirical_BH"]) <= 1e-14,
    "zero_sig_differences": int(s["n_significant_diff_p"]) == 0 and int(s["n_significant_diff_q_BH_four_collections"]) == 0 and int(s["n_significant_diff_matched_empirical_p"]) == 0 and int(s["n_significant_diff_matched_empirical_BH"]) == 0,
    "zero_sig_after_calibration": int(s["significant_after_calibration"]) == 0,
}
for k, v in checks.items():
    print(("PASS " if v else "FAIL ") + k)
print("ALL_CHECKS_PASS=%s" % all(checks.values()))
raise SystemExit(0 if all(checks.values()) else 1)
