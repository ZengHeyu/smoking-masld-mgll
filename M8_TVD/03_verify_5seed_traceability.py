# -*- coding: utf-8 -*-
"""G-M8-6 / TS33: verify the 18-gene x 5-seed virtual-knockout traceability table (32750)
against the five freshly re-run MGLL knockout results (02_5seed_perturb_check.R).

Inputs:
  --pert-dir  out/M8_TVD/pert5seed/mgll_pert_seed2001..2005.tsv
  --arch-32750  .../数据和历史输出/32750_P0_MGLL_18DRG_5seed_traceability.tsv
  --arch-34893  .../数据和历史输出/34893_MGLL_5seed_median_Z.tsv (distance cross-check only)
  --out-dir   out/M8_TVD
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd

SEEDS = [2001, 2002, 2003, 2004, 2005]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pert-dir', required=True)
    ap.add_argument('--arch-32750', required=True)
    ap.add_argument('--arch-34893', required=True)
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    pert = Path(a.pert_dir)
    arch = pd.read_csv(a.arch_32750, sep='\t')
    df = pd.concat([pd.read_csv(pert / f'mgll_pert_seed{s}.tsv', sep='\t') for s in SEEDS])
    piv = {c: df.pivot(index='gene', columns='seed', values=c) for c in ['distance', 'Z', 'p.adj', 'FC']}
    syms = arch['verifiable_symbol'].tolist()
    checks = []
    def chk(name, ok, detail):
        checks.append(dict(check=name, pass_=bool(ok), detail=detail))
        print(('PASS ' if ok else 'FAIL ') + name + ': ' + detail)

    # 1) 18 genes x 5 seeds: distance, Z, q
    for s in SEEDS:
        d = np.abs(arch[f'dist_seed{s}'].to_numpy() - piv['distance'].reindex(syms)[s].to_numpy())
        z = np.abs(arch[f'Z_seed{s}'].to_numpy() - piv['Z'].reindex(syms)[s].to_numpy())
        q = np.abs(arch[f'q_seed{s}'].to_numpy() - piv['p.adj'].reindex(syms)[s].to_numpy())
        chk(f'dist_seed{s}', float(d.max()) < 1e-12, f'max|d|={d.max():.2e}')
        chk(f'Z_seed{s}', float(z.max()) < 1e-3, f'max|d|={z.max():.4g}')
        chk(f'q_seed{s}', float(q.max()) < 1e-9, f'max|d|={q.max():.2e}')

    # 2) derived columns
    medD = piv['distance'].median(axis=1).reindex(syms); medZ = piv['Z'].median(axis=1).reindex(syms)
    medQ = piv['p.adj'].median(axis=1).reindex(syms); medFC = piv['FC'].median(axis=1).reindex(syms)
    maxQ = piv['p.adj'].max(axis=1).reindex(syms); ksig = (piv['p.adj'] < 0.05).sum(axis=1).reindex(syms)
    dd = lambda a_, b_: float(np.abs(np.asarray(a_) - np.asarray(b_)).max())
    chk('median_distance', dd(arch.median_distance, medD) < 1e-12, f'max|d|={dd(arch.median_distance, medD):.2e}')
    chk('median_Z', dd(arch.median_Z, medZ) < 1e-3, f'max|d|={dd(arch.median_Z, medZ):.4g}')
    chk('median_q_BH', dd(arch.median_q_BH, medQ) < 1e-9, f'max|d|={dd(arch.median_q_BH, medQ):.2e}')
    chk('median_FC', dd(arch.median_FC, medFC) < 1e-6, f'max|d|={dd(arch.median_FC, medFC):.2e}')
    chk('max_q_BH', dd(arch.max_q_BH, maxQ) < 1e-9, f'max|d|={dd(arch.max_q_BH, maxQ):.2e}')
    chk('k_sig_discovery_of_5', bool((arch.k_sig_discovery_of_5.to_numpy() == ksig.to_numpy()).all()),
        f'{(arch.k_sig_discovery_of_5.to_numpy() == ksig.to_numpy()).sum()}/18; all={sorted(set(ksig.tolist()))}')

    # 3) 34893: median_distance should match for all 1358 genes; its median_Z is a different
    #    (control-referenced) Z metric, not dRegulation's per-seed Z -> not comparable.
    mz = pd.read_csv(a.arch_34893, sep='\t')
    newD = piv['distance'].median(axis=1)
    j = mz.merge(newD.rename('median_distance_new'), left_on='gene', right_index=True, how='left')
    chk('34893_median_distance_all1358', float(np.abs(j.median_distance - j.median_distance_new).max()) < 1e-12,
        f'n={len(j)}; max|d|={np.abs(j.median_distance - j.median_distance_new).max():.2e}')
    note_34893_z = dict(n=int(len(mz)), pearson_r=float(np.corrcoef(mz.sort_values('gene').median_Z,
                        piv['Z'].median(axis=1).reindex(mz.sort_values('gene').gene).to_numpy())[0, 1]),
                        note='34893 median_Z is not dRegulation per-seed Z (median_Z differs; corr ~0.2). Used only for median_distance cross-check.')

    # per-18-gene result table
    res = arch[['verifiable_symbol', 'rank_median_pct']].copy()
    for s in SEEDS:
        res[f'dist_seed{s}_new'] = piv['distance'].reindex(syms)[s].to_numpy()
        res[f'Z_seed{s}_new'] = piv['Z'].reindex(syms)[s].to_numpy()
        res[f'q_seed{s}_new'] = piv['p.adj'].reindex(syms)[s].to_numpy()
    res['median_distance_new'] = medD.to_numpy(); res['median_Z_new'] = medZ.to_numpy()
    res.to_csv(out / 'TS33_32750_5seed_check.tsv', sep='\t', index=False)
    summary = dict(n_genes=len(syms), n_seeds=5, n_checks=len(checks),
                   n_pass=int(sum(c['pass_'] for c in checks)), all_pass=all(c['pass_'] for c in checks),
                   note_34893_medianZ=note_34893_z, checks=checks)
    (out / 'TS33_32750_5seed_check_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    print('ALL_CHECKS_PASS =', summary['all_pass'], f"({summary['n_pass']}/{summary['n_checks']})")
    print('note_34893:', note_34893_z)


if __name__ == '__main__':
    main()
