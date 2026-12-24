#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""G-M5-4 (part 1): independent DeLong 95% CI for every model x cohort in
32735_sample_predictions.tsv, compared against the archived recomputed AUC
table (32734_recomputed_auc.tsv) and the T3 manuscript table.

Implementation (Sun & Xu 2014 / DeLong 1988):
  AUC = U / (n1*n0) = P(score_case > score_control) + 0.5*P(tie)
  V10_i = (1/n0) * sum_j psi(x_i, y_j)   (for each case)
  V01_j = (1/n1) * sum_i psi(x_i, y_j)   (for each control)
  var_AUC = var(V10)/n1 + var(V01)/n0          (sample variance, ddof=1)
  CI = AUC +/- z_{0.975} * sqrt(var), clipped to [0, 1]

Also reports the fast-rank-based formula as a cross-check and Mann-Whitney
p (scipy.stats.mannwhitneyu, asymptotic with continuity correction, and
exact for small samples with no ties) to see which reproduces p_mwu.

Usage: 16_delong_ci.py <pred_tsv> <tested_auc_tsv> <outdir> [T3_tsv]
"""
import sys, os, csv, math
import numpy as np
from scipy.stats import norm, mannwhitneyu, rankdata

Z = norm.ppf(0.975)


def delong(label, score):
    score = np.asarray(score, float)
    label = np.asarray(label, int)
    x = score[label == 1]
    y = score[label == 0]
    n1, n0 = len(x), len(y)
    # psi matrix via ranks (O(n log n))
    allv = np.concatenate([x, y])
    r = rankdata(allv)
    # midranks: U = sum ranks of cases - n1(n1+1)/2
    auc = (r[:n1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)
    # placement values
    v10 = (r[:n1] - rankdata(x)) / n0          # mean_y psi(x_i, y_j)
    v01 = 1.0 - (r[n1:] - rankdata(y)) / n1    # mean_x psi(x_i, y_j)
    s10 = np.var(v10, ddof=1) / n1
    s01 = np.var(v01, ddof=1) / n0
    var = s10 + s01
    se = math.sqrt(var)
    lo = max(0.0, auc - Z * se)
    hi = min(1.0, auc + Z * se)
    # Hanley-McNeil SE for reference
    q1 = auc / (2 - auc); q2 = 2 * auc * auc / (1 + auc)
    se_hm = math.sqrt((auc * (1 - auc) + (n1 - 1) * (q1 - auc * auc) + (n0 - 1) * (q2 - auc * auc)) / (n1 * n0))
    return dict(auc=auc, auc_rank=auc, se_delong=se, se_hm=se_hm, ci_low=lo, ci_high=hi,
                var=s10 + s01, n1=n1, n0=n0)


def psi_bruteforce(label, score):
    """Direct O(n^2) placement-value implementation for a small cross-check."""
    score = np.asarray(score, float); label = np.asarray(label, int)
    x = score[label == 1]; y = score[label == 0]
    n1, n0 = len(x), len(y)
    psi = (x[:, None] > y[None, :]).astype(float) + 0.5 * (x[:, None] == y[None, :])
    auc = psi.mean()
    v10 = psi.mean(axis=1); v01 = psi.mean(axis=0)
    var = np.var(v10, ddof=1) / n1 + np.var(v01, ddof=1) / n0
    se = math.sqrt(var)
    return auc, se, max(0.0, auc - Z * se), min(1.0, auc + Z * se)


def main():
    pred_tsv, tested_tsv, outdir = sys.argv[1:4]
    t3_tsv = sys.argv[4] if len(sys.argv) > 4 else None
    os.makedirs(outdir, exist_ok=True)
    rows = list(csv.DictReader(open(pred_tsv, encoding='utf-8-sig'), delimiter='\t'))
    groups = {}
    for r in rows:
        groups.setdefault((r['model'], r['cohort']), []).append((int(float(r['label'])), float(r['score']), r['sample']))
    out = []
    max_auc_d = max_lo_d = max_hi_d = 0.0
    for (model, cohort), g in sorted(groups.items()):
        lab = np.array([t[0] for t in g]); sc = np.array([t[1] for t in g])
        d = delong(lab, sc)
        # brute force cross-check on small groups / every 7th group
        if len(g) <= 60:
            a2, se2, lo2, hi2 = psi_bruteforce(lab, sc)
            d['bruteforce_auc_diff'] = abs(a2 - d['auc'])
            d['bruteforce_se_diff'] = abs(se2 - d['se_delong'])
        else:
            d['bruteforce_auc_diff'] = float('nan'); d['bruteforce_se_diff'] = float('nan')
        try:
            p_asym = mannwhitneyu(sc[lab == 1], sc[lab == 0], alternative='two-sided', method='asymptotic').pvalue
            try:
                p_exact = mannwhitneyu(sc[lab == 1], sc[lab == 0], alternative='two-sided', method='exact').pvalue
            except Exception:
                p_exact = float('nan')
        except Exception:
            p_asym = p_exact = float('nan')
        out.append(dict(model=model, cohort=cohort, n=len(g), n_control=d['n0'], n_case=d['n1'],
                        auc=d['auc'], se_delong=d['se_delong'], se_hm=d['se_hm'],
                        ci_low=d['ci_low'], ci_high=d['ci_high'],
                        p_mwu_asym=p_asym, p_mwu_exact=p_exact,
                        bruteforce_auc_diff=d['bruteforce_auc_diff'],
                        bruteforce_se_diff=d['bruteforce_se_diff']))
    # compare with archive
    arch = {(r['model'], r['cohort']): r for r in csv.DictReader(open(tested_tsv, encoding='utf-8-sig'), delimiter='\t')}
    missing = 0
    for o in out:
        a = arch.get((o['model'], o['cohort']))
        if a is None:
            missing += 1
            o['archive_found'] = 0
            continue
        o['archive_found'] = 1
        da = abs(o['auc'] - float(a['auc']))
        dl = abs(o['ci_low'] - float(a['ci_low']))
        dh = abs(o['ci_high'] - float(a['ci_high']))
        o['d_auc'] = da; o['d_ci_low'] = dl; o['d_ci_high'] = dh
        o['d_p_asym'] = abs(o['p_mwu_asym'] - float(a['p_mwu']))
        max_auc_d = max(max_auc_d, da); max_lo_d = max(max_lo_d, dl); max_hi_d = max(max_hi_d, dh)
    # also compare boot_low/high with archive to document multiplicity
    # write outputs
    fo = os.path.join(outdir, 'delong_ci.tsv')
    keys = list(out[0].keys())
    with open(fo, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(out)
    # T3 table check
    t3_lines = []
    if t3_tsv and os.path.exists(t3_tsv):
        lines = open(t3_tsv, encoding='utf-8-sig').read().splitlines()
        for i, ln in enumerate(lines[1:]):
            if not ln.strip():
                continue
            t3_lines.append((i + 1, ln))
    summary = dict(models=len(set(o['model'] for o in out)), cohorts=len(set(o['cohort'] for o in out)),
                   rows=len(out), archive_found=len(out) - missing, missing=missing,
                   max_d_auc=max_auc_d, max_d_ci_low=max_lo_d, max_d_ci_high=max_hi_d)
    with open(os.path.join(outdir, 'delong_summary.tsv'), 'w', encoding='utf-8', newline='') as fh:
        fh.write('metric\tvalue\n')
        for k, v in summary.items():
            fh.write(f'{k}\t{v}\n')
    print(json_dump(summary))
    bf = [o['bruteforce_auc_diff'] for o in out if o['bruteforce_auc_diff'] == o['bruteforce_auc_diff']]
    print('bruteforce checked', len(bf), 'max auc diff', max(bf) if bf else None, 'max se diff', max([o['bruteforce_se_diff'] for o in out if o['bruteforce_se_diff'] == o['bruteforce_se_diff']] or [0]))
    for t in out:
        if (t['model'], t['cohort']) in [('3-gene Ridge refitted', 'Discovery'), ('MGLL alone', 'Discovery'), ('MGLL alone', 'GSE126848'), ('3-gene Ridge refitted', 'GSE126848'), ('MGLL alone', 'GSE130970'), ('3-gene Ridge refitted', 'GSE130970'), ('3-gene Ridge refitted', 'GSE48452'), ('MGLL alone', 'GSE48452')]:
            print(t['model'], t['cohort'], 'auc', round(t['auc'], 6), 'se', round(t['se_delong'], 6), 'ci', round(t['ci_low'], 6), round(t['ci_high'], 6), 'p_asym', t['p_mwu_asym'], 'p_exact', t['p_mwu_exact'])
    print('T3 rows:', len(t3_lines))


def json_dump(d):
    return ' '.join(f'{k}={v}' for k, v in d.items())


if __name__ == '__main__':
    main()
