#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M4 上游-1：从 ChEMBL 公共 API 拉取 CHEMBL3（尼古丁）母体、6 个盐型/子级、2 个立体异构体的活性记录与全部靶点元数据。

来源：dcy 交接包 02_复现脚本/01_fetch_chembl.py（2026-12-05，原为 Mac 绝对路径）。
改动：路径改为相对/参数；SSL 上下文自适应系统证书；仅使用 Python 标准库。
输出目录默认 ../../data/M4_targets/chembl_raw/：
  chembl_status.json, chembl_CHEMBL3_hierarchy.json, chembl_stereoisomers_molecules.json,
  chembl_CHEMBL3_activities.json, chembl_CHEMBL3_salts_activities.json,
  chembl_stereoisomers_activities.json, chembl_targets.json
需要外网访问 www.ebi.ac.uk（2026-12-23 学校平台 curl 返回 200）。
"""
import argparse
import json
import os
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

DEFAULT_RAW = Path(__file__).resolve().parents[2] / "data" / "M4_targets" / "chembl_raw"
RAW_DIR = DEFAULT_RAW
CHEMBL_BASE = "https://www.ebi.ac.uk"
HEADERS = {
    "User-Agent": "Smoke-MASLD-Stage1/1.0 (academic research)",
    "Accept": "application/json",
}


def make_ssl_context():
    ctx = ssl.create_default_context()
    extra_ca = os.environ.get("SSL_CERT_FILE")
    if extra_ca and os.path.exists(extra_ca):
        try:
            ctx.load_verify_locations(cafile=extra_ca)
        except Exception:
            pass
    return ctx


SSL_CTX = make_ssl_context()


def fetch_json(url, retries=4, sleep_sec=0.35):
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as resp:
                data = resp.read().decode("utf-8")
                return json.loads(data)
        except Exception as exc:
            last_err = exc
            time.sleep(sleep_sec * (2 ** attempt))
    raise RuntimeError(f"Failed fetching {url}: {last_err}")


def fetch_paginated(first_url, list_key):
    items = []
    next_url = first_url
    expected_total = None
    pages = 0
    while next_url:
        if next_url.startswith("/"):
            next_url = CHEMBL_BASE + next_url
        payload = fetch_json(next_url)
        pages += 1
        meta = payload.get("page_meta") or {}
        if expected_total is None:
            expected_total = meta.get("total_count")
        batch = payload.get(list_key) or []
        items.extend(batch)
        next_url = meta.get("next")
        time.sleep(0.15)
    if expected_total is not None and len(items) != expected_total:
        raise RuntimeError(
            f"Pagination count mismatch for {first_url}: got {len(items)}, expected {expected_total}"
        )
    return {"total_count": expected_total, "pages": pages, list_key: items}


def save_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)


def main():
    global RAW_DIR
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(DEFAULT_RAW))
    args = ap.parse_args()
    RAW_DIR = Path(args.outdir)
    RAW_DIR.mkdir(parents=True, exist_ok=True)

    # 1. ChEMBL status
    status = fetch_json(f"{CHEMBL_BASE}/chembl/api/data/status.json")
    save_json(RAW_DIR / "chembl_status.json", status)
    print(f"ChEMBL version: {status.get('chembl_db_version')} release_date: {status.get('chembl_release_date')}", flush=True)

    # 2. CHEMBL3 hierarchy (parent + salts/children) + stereoisomers
    hierarchy = fetch_paginated(
        f"{CHEMBL_BASE}/chembl/api/data/molecule.json?molecule_hierarchy__parent_chembl_id=CHEMBL3&limit=1000",
        "molecules",
    )
    save_json(RAW_DIR / "chembl_CHEMBL3_hierarchy.json", hierarchy)

    salt_ids = sorted(
        {
            m["molecule_chembl_id"]
            for m in hierarchy["molecules"]
            if m.get("molecule_chembl_id") and m["molecule_chembl_id"] != "CHEMBL3"
        }
    )
    print(f"Hierarchy molecules: {len(hierarchy['molecules'])}, salt/child IDs ({len(salt_ids)}): {salt_ids}", flush=True)

    stereo_mols = fetch_paginated(
        f"{CHEMBL_BASE}/chembl/api/data/molecule.json?molecule_chembl_id__in=CHEMBL440464,CHEMBL9732&limit=1000",
        "molecules",
    )
    save_json(RAW_DIR / "chembl_stereoisomers_molecules.json", stereo_mols)

    # 3. Activities for CHEMBL3, salts, stereoisomers
    act_chembl3 = fetch_paginated(
        f"{CHEMBL_BASE}/chembl/api/data/activity.json?molecule_chembl_id=CHEMBL3&limit=1000",
        "activities",
    )
    save_json(RAW_DIR / "chembl_CHEMBL3_activities.json", act_chembl3)
    print(f"CHEMBL3 activities: {len(act_chembl3['activities'])} (total_count={act_chembl3['total_count']})", flush=True)

    salts_by_mol = {}
    all_salt_acts = []
    for sid in salt_ids:
        res = fetch_paginated(
            f"{CHEMBL_BASE}/chembl/api/data/activity.json?molecule_chembl_id={sid}&limit=1000",
            "activities",
        )
        salts_by_mol[sid] = res["total_count"]
        all_salt_acts.extend(res["activities"])
    act_salts = {
        "salt_ids": salt_ids,
        "counts_by_molecule": salts_by_mol,
        "total_count": len(all_salt_acts),
        "activities": all_salt_acts,
    }
    save_json(RAW_DIR / "chembl_CHEMBL3_salts_activities.json", act_salts)
    print(f"CHEMBL3 salts activities: {len(all_salt_acts)}, per salt: {salts_by_mol}", flush=True)

    stereo_by_mol = {}
    all_stereo_acts = []
    for sid in ["CHEMBL440464", "CHEMBL9732"]:
        res = fetch_paginated(
            f"{CHEMBL_BASE}/chembl/api/data/activity.json?molecule_chembl_id={sid}&limit=1000",
            "activities",
        )
        stereo_by_mol[sid] = res["total_count"]
        all_stereo_acts.extend(res["activities"])
    act_stereo = {
        "stereoisomer_ids": ["CHEMBL440464", "CHEMBL9732"],
        "counts_by_molecule": stereo_by_mol,
        "total_count": len(all_stereo_acts),
        "activities": all_stereo_acts,
    }
    save_json(RAW_DIR / "chembl_stereoisomers_activities.json", act_stereo)
    print(f"Stereoisomer activities: {len(all_stereo_acts)}, per mol: {stereo_by_mol}", flush=True)

    # 4. Target metadata for all unique target_chembl_id
    target_ids = sorted(
        {
            a["target_chembl_id"]
            for a in (act_chembl3["activities"] + all_salt_acts + all_stereo_acts)
            if a.get("target_chembl_id")
        }
    )
    print(f"Unique target_chembl_id count: {len(target_ids)}", flush=True)
    targets = []
    batch_size = 50
    for i in range(0, len(target_ids), batch_size):
        chunk = target_ids[i : i + batch_size]
        joined = ";".join(chunk)
        payload = fetch_paginated(
            f"{CHEMBL_BASE}/chembl/api/data/target/set/{urllib.parse.quote(joined)}.json?limit=1000",
            "targets",
        )
        targets.extend(payload["targets"])
    save_json(RAW_DIR / "chembl_targets.json", {"total_count": len(targets), "targets": targets})
    print(f"Fetched target records: {len(targets)}", flush=True)


if __name__ == "__main__":
    main()
