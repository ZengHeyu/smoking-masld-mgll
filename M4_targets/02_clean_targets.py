#!/usr/bin/env python3
"""M4 上游-2 (portable): clean ChEMBL activities, map UniProt->HGNC via refer.UniProt.txt, merge with Swiss/SEA, optional DEG intersection.

Adapted from dcy 交接包 02_复现脚本/02_clean_targets_and_deg.py (2026-12-05); only paths/CLI were changed.
"""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

DEFAULT_DATA = Path(__file__).resolve().parents[2] / "data" / "M4_targets"
RAW_DIR = DEFAULT_DATA / "chembl_raw"
OUT_DIR = DEFAULT_DATA / "out_clean"
REFER_UNIPROT = DEFAULT_DATA / "refer.UniProt.txt"
SWISS_PATH = DEFAULT_DATA / "SwissTargetPrediction.txt"
SEA_PATH = DEFAULT_DATA / "SEA.txt"
DEG_SUB_PATH = Path("")
DEG_RAW_PATH = Path("")

ALLOWED_TARGET_TYPES = {"SINGLE PROTEIN", "PROTEIN COMPLEX", "PROTEIN COMPLEX GROUP"}
POTENCY_TYPES = {"IC50", "Ki", "EC50", "AC50"}
NEG_PATTERNS = ("not active", "inactive", "no activity", "not determined", "inhibition < 50%")


def load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def load_gene_list(path):
    genes = []
    seen = set()
    with open(path, encoding="utf-8") as f:
        for line in f:
            g = line.strip()
            if g and g not in seen:
                seen.add(g)
                genes.append(g)
    return genes


def load_refer_uniprot(path):
    acc_to_info = {}
    with open(path, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            acc = (row.get("Entry") or "").strip()
            gnames = (row.get("Gene Names") or "").strip()
            primary = gnames.split()[0] if gnames else ""
            entry_name = (row.get("Entry Name") or "").strip()
            acc_to_info[acc] = {
                "hgnc": primary,
                "entry_name": entry_name,
                "all_gene_names": gnames,
                "reviewed": (row.get("Reviewed") or "").strip(),
            }
    return acc_to_info


def classify_record(act, target_meta):
    """Apply the 4 cleaning rules and return (status, details_dict)."""
    tid = act.get("target_chembl_id") or ""
    tmeta = target_meta.get(tid, {})
    t_org = (act.get("target_organism") or tmeta.get("organism") or "").strip()
    t_type = (tmeta.get("target_type") or "").strip()

    # Rule 1: Homo sapiens + single protein or protein complex
    if t_org != "Homo sapiens":
        return "EXCLUDED_NON_HUMAN", {"t_org": t_org, "t_type": t_type}
    if t_type not in ALLOWED_TARGET_TYPES:
        return f"EXCLUDED_TARGET_TYPE:{t_type}", {"t_org": t_org, "t_type": t_type}

    # Rule 2: Explicit negative records
    st_txt = (act.get("standard_text_value") or "").strip()
    txt = (act.get("text_value") or "").strip()
    cmt = (act.get("activity_comment") or "").strip()
    dvc = (act.get("data_validity_comment") or "").strip()
    combined_txt = f"{st_txt} | {txt} | {cmt}".lower()
    if any(pat in combined_txt for pat in NEG_PATTERNS):
        return "EXCLUDED_EXPLICIT_NEGATIVE", {"t_org": t_org, "t_type": t_type}
    if "inconclusive" in combined_txt:
        return "EXCLUDED_INCONCLUSIVE", {"t_org": t_org, "t_type": t_type}
    if dvc:
        return f"EXCLUDED_DVC:{dvc}", {"t_org": t_org, "t_type": t_type}

    # Rule 3: Explicit positive threshold
    pchembl_raw = act.get("pchembl_value")
    pchembl = float(pchembl_raw) if pchembl_raw not in (None, "") else None
    stype = (act.get("standard_type") or "").strip()
    rel = (act.get("standard_relation") or "").strip()
    sval_raw = act.get("standard_value")
    sunits = (act.get("standard_units") or "").strip()

    val_nm = None
    if sval_raw not in (None, ""):
        try:
            fv = float(sval_raw)
            if sunits == "nM":
                val_nm = fv
            elif sunits == "uM":
                val_nm = fv * 1000.0
        except (TypeError, ValueError):
            pass

    if pchembl is not None:
        tier = "POS_PCHEMBL_GE5" if pchembl >= 5.0 else "POS_PCHEMBL_LT5"
        return tier, {
            "pchembl": pchembl,
            "val_nm": val_nm,
            "stype": stype,
            "rel": rel,
            "sunits": sunits,
        }

    if stype in POTENCY_TYPES and val_nm is not None and val_nm <= 10000.0 and rel not in (">", ">="):
        return "POS_QUANT_LE10UM", {
            "pchembl": None,
            "val_nm": val_nm,
            "stype": stype,
            "rel": rel,
            "sunits": sunits,
        }

    if stype in POTENCY_TYPES and val_nm is not None and rel in (">", ">=") and val_nm >= 10000.0:
        return "EXCLUDED_GT10UM", {"val_nm": val_nm, "stype": stype, "rel": rel}

    return "EXCLUDED_NO_POSITIVE_THRESHOLD", {"stype": stype, "rel": rel, "val_nm": val_nm, "sunits": sunits}


def map_target_to_hgnc(tmeta, uniprot_map):
    comps = tmeta.get("target_components") or []
    mapped = []
    for c in comps:
        acc = (c.get("accession") or "").strip()
        if not acc:
            continue
        if acc in uniprot_map and uniprot_map[acc]["hgnc"]:
            mapped.append(
                {
                    "accession": acc,
                    "hgnc": uniprot_map[acc]["hgnc"],
                    "entry_name": uniprot_map[acc]["entry_name"],
                    "source": "refer.UniProt.txt",
                }
            )
        else:
            syns = [
                s.get("component_synonym")
                for s in (c.get("target_component_synonyms") or [])
                if s.get("syn_type") == "GENE_SYMBOL" and s.get("component_synonym")
            ]
            if syns:
                mapped.append(
                    {
                        "accession": acc,
                        "hgnc": syns[0].strip(),
                        "entry_name": "",
                        "source": "chembl_target_synonyms",
                    }
                )
    return mapped


def summarize_act(act):
    st = act.get("standard_type") or ""
    rel = act.get("standard_relation") or ""
    sv = act.get("standard_value")
    su = act.get("standard_units") or ""
    pc = act.get("pchembl_value")
    mol = act.get("molecule_chembl_id") or ""
    tid = act.get("target_chembl_id") or ""
    s = f"{mol}/{tid}: {st} {rel}{sv if sv is not None else ''} {su}".strip()
    if pc is not None:
        s += f" (pChEMBL={pc})"
    return s


def load_deg_table(path, key_col):
    out = {}
    with open(path, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            g = (row.get(key_col) or "").strip()
            if not g:
                continue
            out[g] = {
                "logFC": float(row["logFC"]),
                "t": float(row["t"]),
                "P.Value": float(row["P.Value"]),
                "adj.P.Val": float(row["adj.P.Val"]),
            }
    return out


def main():
    global RAW_DIR, OUT_DIR, REFER_UNIPROT, SWISS_PATH, SEA_PATH
    ap = argparse.ArgumentParser(description="Clean ChEMBL activities and build target pools (portable version of dcy 20260605 script).")
    ap.add_argument("--rawdir", default=str(RAW_DIR))
    ap.add_argument("--outdir", default=str(OUT_DIR))
    ap.add_argument("--refer-uniprot", default=str(REFER_UNIPROT))
    ap.add_argument("--swiss", default=str(SWISS_PATH))
    ap.add_argument("--sea", default=str(SEA_PATH))
    ap.add_argument("--deg-sub", default="", help="optional first DEG table; enables Step 1.2 intersection")
    ap.add_argument("--deg-raw", default="", help="optional second DEG table; enables Step 1.2 intersection")
    args = ap.parse_args()
    RAW_DIR = Path(args.rawdir)
    OUT_DIR = Path(args.outdir)
    REFER_UNIPROT = Path(args.refer_uniprot)
    SWISS_PATH = Path(args.swiss)
    SEA_PATH = Path(args.sea)
    DEG_SUB_PATH = Path(args.deg_sub) if args.deg_sub else Path("")
    DEG_RAW_PATH = Path(args.deg_raw) if args.deg_raw else Path("")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    act_p = load_json(RAW_DIR / "chembl_CHEMBL3_activities.json")["activities"]
    act_s = load_json(RAW_DIR / "chembl_CHEMBL3_salts_activities.json")["activities"]
    act_st = load_json(RAW_DIR / "chembl_stereoisomers_activities.json")["activities"]
    targets_list = load_json(RAW_DIR / "chembl_targets.json")["targets"]
    target_meta = {t["target_chembl_id"]: t for t in targets_list}

    uniprot_map = load_refer_uniprot(REFER_UNIPROT)

    # Verify historic mapping fixes
    historic_checks = ["P11230", "P10635", "P41595", "P00734"]
    print("=== Historic UniProt -> HGNC verification ===")
    for acc in historic_checks:
        info = uniprot_map.get(acc, {})
        print(f"  {acc}: entry_name={info.get('entry_name')} -> HGNC={info.get('hgnc')}")

    cohorts = {
        "CHEMBL3_only": act_p,
        "CHEMBL3_plus_6salts": act_p + act_s,
        "CHEMBL3_salts_plus_stereoisomers": act_p + act_s + act_st,
    }

    # Cohort cleaning stats
    cohort_rows = []
    pos_genes_by_cohort = {}
    gene_details_by_cohort = {}

    for cname, acts in cohorts.items():
        counts = defaultdict(int)
        gene_records = defaultdict(list)
        all_human_gene_statuses = defaultdict(set)

        for a in acts:
            status, det = classify_record(a, target_meta)
            counts[status] += 1
            tmeta = target_meta.get(a.get("target_chembl_id") or "", {})
            if (a.get("target_organism") or tmeta.get("organism") or "").strip() == "Homo sapiens" and (
                tmeta.get("target_type") or ""
            ).strip() in ALLOWED_TARGET_TYPES:
                for m in map_target_to_hgnc(tmeta, uniprot_map):
                    all_human_gene_statuses[m["hgnc"]].add(status)
                    if status.startswith("POS_"):
                        gene_records[m["hgnc"]].append((a, status, det, m))

        pos_genes = set(gene_records.keys())
        pos_genes_by_cohort[cname] = pos_genes
        gene_details_by_cohort[cname] = (gene_records, all_human_gene_statuses)
        cohort_rows.append(
            {
                "cohort": cname,
                "total_records": len(acts),
                "pos_pchembl_ge5": counts["POS_PCHEMBL_GE5"],
                "pos_pchembl_lt5": counts["POS_PCHEMBL_LT5"],
                "pos_quant_le10uM": counts["POS_QUANT_LE10UM"],
                "total_positive_records": counts["POS_PCHEMBL_GE5"] + counts["POS_PCHEMBL_LT5"] + counts["POS_QUANT_LE10UM"],
                "excl_non_human": counts["EXCLUDED_NON_HUMAN"],
                "excl_target_type": sum(v for k, v in counts.items() if k.startswith("EXCLUDED_TARGET_TYPE:")),
                "excl_explicit_negative": counts["EXCLUDED_EXPLICIT_NEGATIVE"],
                "excl_inconclusive_or_dvc": counts["EXCLUDED_INCONCLUSIVE"] + sum(v for k, v in counts.items() if k.startswith("EXCLUDED_DVC:")),
                "excl_gt10uM": counts["EXCLUDED_GT10UM"],
                "excl_no_pos_threshold": counts["EXCLUDED_NO_POSITIVE_THRESHOLD"],
                "positive_hgnc_genes": len(pos_genes),
                "positive_hgnc_list": ";".join(sorted(pos_genes)),
            }
        )

    with open(OUT_DIR / "ChEMBL_分子口径对比.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cohort_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cohort_rows)

    # Use CHEMBL3_plus_6salts as primary ChEMBL positive pool (also track parent-only differences)
    primary_records, primary_all_status = gene_details_by_cohort["CHEMBL3_plus_6salts"]
    parent_records, _ = gene_details_by_cohort["CHEMBL3_only"]

    # Build full human tested index across CHEMBL3 + salts + stereoisomers (plus note CHEMBL3_plus_6salts)
    _, full_all_status = gene_details_by_cohort["CHEMBL3_salts_plus_stereoisomers"]
    index_rows = []
    for g in sorted(primary_all_status.keys() | full_all_status.keys()):
        st_main = primary_all_status.get(g, set())
        st_full = full_all_status.get(g, set())
        if "POS_PCHEMBL_GE5" in st_main or "POS_QUANT_LE10UM" in st_main:
            label = "POSITIVE_STRICT"
        elif "POS_PCHEMBL_LT5" in st_main:
            label = "POSITIVE_WEAK_PCHEMBL_LT5"
        elif st_main:
            label = "TESTED_NEGATIVE_OR_NO_POS"
        else:
            label = "STEREO_ONLY_OR_OTHER"
        index_rows.append(
            {
                "gene": g,
                "chembl3_salts_label": label,
                "chembl3_salts_statuses": ";".join(sorted(st_main)),
                "with_stereoisomers_statuses": ";".join(sorted(st_full)),
            }
        )
    with open(OUT_DIR / "ChEMBL_全人源靶点活性状态索引.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(index_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(index_rows)
    tested_status_map = {r["gene"]: r["chembl3_salts_label"] for r in index_rows}

    # Output ChEMBL_positive_HGNC.tsv
    chembl_pos_rows = []
    for g in sorted(primary_records.keys()):
        recs = primary_records[g]
        accs = sorted({m["accession"] for _, _, _, m in recs})
        tids = sorted({a["target_chembl_id"] for a, _, _, _ in recs})
        ttypes = sorted({(target_meta[a["target_chembl_id"]].get("target_type") or "") for a, _, _, _ in recs})
        msources = sorted({m["source"] for _, _, _, m in recs})
        pvals = [det["pchembl"] for _, _, det, _ in recs if det.get("pchembl") is not None]
        pot_pairs = [
            (det["val_nm"], det.get("stype") or "")
            for _, _, det, _ in recs
            if det.get("val_nm") is not None and det.get("stype") in POTENCY_TYPES and det.get("rel") not in (">", ">=")
        ]
        min_nm, min_type = min(pot_pairs, key=lambda x: x[0]) if pot_pairs else (None, "")
        passes_strict = any(st in ("POS_PCHEMBL_GE5", "POS_QUANT_LE10UM") for _, st, _, _ in recs)
        in_parent = g in parent_records
        in_salts = any(a.get("molecule_chembl_id") != "CHEMBL3" for a, _, _, _ in recs)
        best_act = max(
            recs,
            key=lambda x: (
                x[2].get("pchembl") if x[2].get("pchembl") is not None else -1.0,
                -(x[2].get("val_nm") if x[2].get("val_nm") is not None else 1e12),
            ),
        )[0]
        chembl_pos_rows.append(
            {
                "gene": g,
                "uniprot_accessions": ";".join(accs),
                "target_chembl_ids": ";".join(tids),
                "target_types": ";".join(ttypes),
                "n_pos_records_CHEMBL3": len(parent_records.get(g, [])),
                "n_pos_records_with_salts": len(recs),
                "max_pchembl": f"{max(pvals):.2f}" if pvals else "",
                "min_potency_nM": f"{min_nm:.2f}" if min_nm is not None else "",
                "min_potency_type": min_type,
                "passes_strict_10uM": str(passes_strict),
                "in_CHEMBL3_parent": str(in_parent),
                "in_salts": str(in_salts),
                "mapping_source": ";".join(msources),
                "top_assay_summary": summarize_act(best_act),
            }
        )

    with open(OUT_DIR / "ChEMBL_positive_HGNC.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(chembl_pos_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(chembl_pos_rows)
    chembl_pos_lookup = {r["gene"]: r for r in chembl_pos_rows}

    # Merge with SwissTargetPrediction (90) and SEA (25)
    swiss_list = load_gene_list(SWISS_PATH)
    sea_list = load_gene_list(SEA_PATH)
    swiss_set = set(swiss_list)
    sea_set = set(sea_list)
    chembl_pos_set = set(primary_records.keys())
    union_genes = sorted(chembl_pos_set | swiss_set | sea_set)

    with open(OUT_DIR / "Compound_positive_union_HGNC.txt", "w", encoding="utf-8") as f:
        for g in union_genes:
            f.write(g + "\n")

    union_rows = []
    for g in union_genes:
        in_c = g in chembl_pos_set
        in_sw = g in swiss_set
        in_se = g in sea_set
        cinfo = chembl_pos_lookup.get(g, {})
        union_rows.append(
            {
                "gene": g,
                "in_ChEMBL_pos": str(in_c),
                "in_Swiss": str(in_sw),
                "in_SEA": str(in_se),
                "n_db_hits": int(in_c) + int(in_sw) + int(in_se),
                "ChEMBL_tested_status": tested_status_map.get(g, "UNTESTED_IN_CHEMBL"),
                "max_pchembl": cinfo.get("max_pchembl", ""),
                "min_potency_nM": cinfo.get("min_potency_nM", ""),
                "min_potency_type": cinfo.get("min_potency_type", ""),
                "passes_strict_10uM": cinfo.get("passes_strict_10uM", ""),
                "uniprot_accessions": cinfo.get("uniprot_accessions", ""),
            }
        )

    with open(OUT_DIR / "Compound_positive_union_annotated.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(union_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(union_rows)

    print(
        f"Pools: ChEMBL_pos={len(chembl_pos_set)}, Swiss={len(swiss_set)}, SEA={len(sea_set)}, Union={len(union_genes)}"
    )

    # Step 1.2: Intersect with DEG tables (optional; logFC >= 0.25 and FDR < 0.05)
    if not (DEG_SUB_PATH != Path("") and DEG_RAW_PATH != Path("") and DEG_SUB_PATH.exists() and DEG_RAW_PATH.exists()):
        print("SKIP DEG intersection: --deg-sub/--deg-raw not supplied or not found")
        return
    deg_sub = load_deg_table(DEG_SUB_PATH, "id")
    deg_raw = load_deg_table(DEG_RAW_PATH, "gene")

    robust_rows = []
    audit_rows = []
    for urow in union_rows:
        g = urow["gene"]
        ds = deg_sub.get(g)
        dr = deg_raw.get(g)
        sub_up = bool(ds and ds["logFC"] >= 0.25 and ds["adj.P.Val"] < 0.05)
        raw_up = bool(dr and dr["logFC"] >= 0.25 and dr["adj.P.Val"] < 0.05)
        sub_dn = bool(ds and ds["logFC"] <= -0.25 and ds["adj.P.Val"] < 0.05)
        raw_dn = bool(dr and dr["logFC"] <= -0.25 and dr["adj.P.Val"] < 0.05)

        if sub_up and raw_up:
            tier = "ROBUST_UP_BOTH"
        elif sub_up or raw_up:
            tier = "SINGLE_COHORT_UP"
        elif sub_dn and raw_dn:
            tier = "ROBUST_DOWN_BOTH"
        else:
            continue

        row = {
            **urow,
            "deg_tier": tier,
            "sub_logFC": f"{ds['logFC']:.6f}" if ds else "",
            "sub_t": f"{ds['t']:.6f}" if ds else "",
            "sub_P": f"{ds['P.Value']:.6e}" if ds else "",
            "sub_FDR": f"{ds['adj.P.Val']:.6e}" if ds else "",
            "raw_logFC": f"{dr['logFC']:.6f}" if dr else "",
            "raw_t": f"{dr['t']:.6f}" if dr else "",
            "raw_P": f"{dr['P.Value']:.6e}" if dr else "",
            "raw_FDR": f"{dr['adj.P.Val']:.6e}" if dr else "",
        }
        audit_rows.append(row)
        if tier == "ROBUST_UP_BOTH":
            robust_rows.append(row)

    if audit_rows:
        with open(OUT_DIR / "双口径交集完整审计表.tsv", "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(audit_rows)

    with open(OUT_DIR / "双口径稳健真阳性靶点.tsv", "w", encoding="utf-8", newline="") as f:
        fields = list(audit_rows[0].keys()) if audit_rows else list(union_rows[0].keys())
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(robust_rows)

    print(f"Robust UP targets ({len(robust_rows)}): {[r['gene'] for r in robust_rows]}")


if __name__ == "__main__":
    main()
