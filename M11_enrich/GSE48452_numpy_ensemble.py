# -*- coding: utf-8 -*-
"""G-M11-1: rebuild GSE48452 external v-score signature and score the 9597 compounds with
the NumPy ensemble reconstruction (no torch), then compare with archived GSE48452 ranks.

Inputs (archive / local):
  --matrix  Rwork/repro/v2/01_bulk/out/normalize/GSE48452.normalize.txt   (20254 genes x 32 samples)
  --archive-sig  hpc_full_pack_20261216/.../图10_化合物评分/GSE48452_签名.tsv
  --checkpoints-dir  复核02/逐图归档/补充验证16/21987   (model_fold_0..2.pt)
  --archive-scores   hpc_full_pack_20261216/.../图10_化合物评分/全部化合物评分.tsv
"""
import argparse, hashlib, pickle, re, zipfile, pickletools
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

HASHES = ['0a27e253713c37f4874318b5ba0c27a9', '0e785196fd046d946f84e4480c81ff53', 'd8e36f6a8f9fa7a22feda7acdd0bee86']

def vscore(expr, disease):
    X = expr.to_numpy(dtype=np.float64)
    d = X[:, disease]; c = X[:, ~disease]
    delta = d.mean(axis=1) - c.mean(axis=1)
    v = (c.mean(axis=1) - d.mean(axis=1)) / (np.sqrt(d.var(axis=1, ddof=0) + c.var(axis=1, ddof=0)) + ((d.var(axis=1, ddof=0) + c.var(axis=1, ddof=0)) == 0))
    return delta, v

def clean(g):
    return (pd.Index(g).astype(str).str.upper().str.replace(r'^ENSG\d+\.', '', regex=True)
            .str.replace('_AT$', '', regex=True).str.replace(r'\..*$', '', regex=True).str.replace('[^A-Z0-9-]', '', regex=True))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--matrix', required=True); ap.add_argument('--archive-sig', required=True)
    ap.add_argument('--checkpoints-dir', required=True); ap.add_argument('--archive-scores', required=True)
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args(); out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    m = pd.read_csv(a.matrix, sep='\t', index_col=0)
    dis = np.asarray(pd.Index(m.columns).str.endswith('_Treat'))
    assert dis.sum() == 18 and (~dis).sum() == 14, (dis.sum(), (~dis).sum())
    delta, v = vscore(m, dis)
    sig = pd.DataFrame({'gene': m.index.astype(str), 'MASLD_minus_control_logFC': delta, 'MASLD_to_control_vscore': v})
    sig.to_csv(out / 'GSE48452_signature_recomputed.tsv', sep='\t', index=False)
    asig = pd.read_csv(a.archive_sig, sep='\t')
    mg = sig.merge(asig, on='gene', suffixes=('_new', '_old'))
    sig_cmp = dict(n_matrix_genes=int(len(sig)), n_archive_genes=int(len(asig)), n_common=int(len(mg)),
                   max_abs_delta_logFC=float((mg.MASLD_minus_control_logFC_new - mg.MASLD_minus_control_logFC_old).abs().max()),
                   max_abs_delta_vscore=float((mg.MASLD_to_control_vscore_new - mg.MASLD_to_control_vscore_old).abs().max()))
    print('signature vs archive:', sig_cmp)
    # numpy ensemble inference on GSE48452 signature
    x = pd.Series(v, index=m.index).copy()
    x.index = clean(x.index)
    x = x[~x.index.duplicated()]
    # Standardise the signature exactly like 21987/ensemble.py: find scale s s.t.
    # std(clip(x/s,-2,2)) == 1, then input clip(x/s,-2,2) (DrugReflector normalisation).
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(lambda scale: (np.std(np.clip(x.values / scale, -2, 2)) - 1) ** 2,
                          bounds=(0, 1000), method='bounded')
    assert res.success
    x = (x / res.x).clip(-2, 2)
    arch = pd.read_csv(a.archive_scores, sep='\t', index_col=0)
    D = Path(a.checkpoints_dir)

    def ensemble_score(xs):
        results = []
        for i, h in enumerate(HASHES):
            f = D / f'model_fold_{i}.pt'
            assert hashlib.md5(f.read_bytes()).hexdigest() == h
            with zipfile.ZipFile(f) as z:
                labels = [val for op, val, _ in pickletools.genops(z.read(f.stem + '/data.pkl')) if op.name == 'BINUNICODE']
                genes = labels[labels.index('input_names') + 1:labels.index('output_names')]
                cpd = labels[labels.index('output_names') + 1:labels.index('params_init')]
                assert len(genes) == 978 and labels[-1] == 'bn-act-drop'
                def tensor(j): return np.frombuffer(z.read(f.stem + '/data/' + str(j)), dtype='<f4')
                vv = xs.reindex(genes, fill_value=0).values.astype('float32')
                for j in [0, 7, 14]:
                    vv = tensor(j).reshape(-1, len(vv)) @ vv + tensor(j + 1)
                    if j < 14:
                        vv = np.maximum(0, (vv - tensor(j + 4)) / np.sqrt(tensor(j + 5) + 1e-5) * tensor(j + 2) + tensor(j + 3))
            results.append(vv)
            print(f'fold{i} logit range', float(vv.min()), float(vv.max()))
        assert len(cpd) == 9597 and len(set(cpd)) == 9597 and set(cpd) == set(arch.index), 'compound universe mismatch'
        return np.mean(results, axis=0).astype(np.float64), cpd

    def compare(score, cpd, as_):
        df = pd.DataFrame({'compound': cpd, 'numpy_logit': score}).set_index('compound').reindex(as_.index)
        df['numpy_rank'] = np.argsort(np.argsort(-df.numpy_logit.to_numpy(), kind='stable')) + 1
        dlog = (df.numpy_logit - as_.GSE48452_model_logit).abs()
        dr = df.numpy_rank - as_.GSE48452_rank
        rank_s = spearmanr(df.numpy_rank, as_.GSE48452_rank).statistic
        c = dict(n_compounds=int(len(df)), max_abs_delta_logit=float(dlog.max()), n_rank_changed=int((dr != 0).sum()),
                 max_abs_rank_delta=int(dr.abs().max()), spearman_rho=float(rank_s),
                 top20_overlap=len(set(df.index[df.numpy_rank <= 20]) & set(as_.index[as_.GSE48452_rank <= 20])),
                 top20_exact=int(((df.numpy_rank <= 20) & (df.numpy_rank == as_.GSE48452_rank)).sum()))
        return df, c

    score, cpd = ensemble_score(x)
    df, cmp = compare(score, cpd, arch)
    print('GSE48452 compounds vs archive [signature from local matrix]:', cmp)
    pd.DataFrame({'GSE48452_model_logit_archive': arch.GSE48452_model_logit, 'GSE48452_numpy_logit': df.numpy_logit,
                  'archive_rank': arch.GSE48452_rank, 'numpy_rank': df.numpy_rank}).sort_values('numpy_rank').to_csv(out / 'GSE48452_compounds_numpy_scores.tsv', sep='\t')

    # second branch: score the archived GSE48452 signature directly. This isolates the
    # NumPy-ensemble reconstruction from the tiny signature difference caused by the matrix.
    av = pd.Series(asig['MASLD_to_control_vscore'].to_numpy(dtype=float), index=asig['gene'].astype(str))
    av.index = clean(av.index); av = av[~av.index.duplicated()]
    res2 = minimize_scalar(lambda scale: (np.std(np.clip(av.values / scale, -2, 2)) - 1) ** 2, bounds=(0, 1000), method='bounded')
    assert res2.success
    av = (av / res2.x).clip(-2, 2)
    score2, cpd2 = ensemble_score(av)
    df2, cmp2 = compare(score2, cpd2, arch)
    print('GSE48452 compounds vs archive [archived signature]:', cmp2)
    pd.DataFrame({'GSE48452_model_logit_archive': arch.GSE48452_model_logit, 'GSE48452_numpy_logit_archsig': df2.numpy_logit,
                  'archive_rank': arch.GSE48452_rank, 'numpy_rank_archsig': df2.numpy_rank}).sort_values('numpy_rank_archsig').to_csv(out / 'GSE48452_compounds_numpy_scores_archived_signature.tsv', sep='\t')
    pd.concat([pd.Series(sig_cmp, dtype='object'), pd.Series(cmp, dtype='object'),
               pd.Series(cmp2, dtype='object').add_suffix('_archived_signature')]).to_csv(out / 'GSE48452_GM11_1_summary.tsv', sep='\t', header=['value'])
    print('written', out)
if __name__ == '__main__':
    main()
