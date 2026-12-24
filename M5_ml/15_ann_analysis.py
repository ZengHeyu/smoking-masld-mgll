# -*- coding: utf-8 -*-
"""Three-gene artificial neural network: training-only selection and evaluation.

The model is a compact 3-2-1 multilayer perceptron (two logistic hidden nodes,
one sigmoid output) trained on the 59-sample discovery set.  The L2 penalty
is selected using training-only repeated stratified cross-validation.

External cohorts:
  * GSE126848 is the prespecified primary liver-tissue RNA-seq validation set.
  * GSE130970 and GSE48452 are secondary external validation cohorts.

Weights are never refitted on an external cohort.  In line with the manuscript's
cross-platform pipeline, every cohort is standardised gene-wise to mean 0 and
sample SD 1 before it is passed to the frozen network.  Training statistics are
used for the training cohort; each external cohort uses its own mean and SD.
This cohort-level calibration is not a single-patient deployable assay.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import platform
import warnings

import numpy as np
import pandas as pd
import scipy
from scipy.stats import mannwhitneyu, norm
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import log_loss, roc_auc_score, roc_curve
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]            # upstream_repro_20261223
IN = ROOT / "data" / "M5_ml" / "inputs"
OUT = ROOT / "out" / "M5_ml" / "ann"
OUT.mkdir(parents=True, exist_ok=True)

GENES = ["MGLL", "CHRNB1", "USP30"]
TRAIN = "Discovery"
PRIMARY = "GSE126848"
SECONDARY = ["GSE130970", "GSE48452"]
EXTERNAL = [PRIMARY] + SECONDARY
ALL_COHORTS = [TRAIN] + EXTERNAL
SEED = 20261215
HIDDEN = (2,)
ALPHAS = [0.0001, 0.001, 0.01, 0.1, 0.3, 1.0, 3.0, 10.0]
N_SPLITS = 5
N_REPEATS = 20
MLP_ARGS = dict(
    hidden_layer_sizes=HIDDEN,
    activation="logistic",
    solver="lbfgs",
    max_iter=5000,
    tol=1e-7,
    n_iter_no_change=50,
    random_state=SEED,
)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def delong_auc_ci(y, score, alpha_conf=0.05):
    """Directional AUC (high score = case) and DeLong score-variance CI."""
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    pos = score[y == 1]
    neg = score[y == 0]
    m, n = len(pos), len(neg)
    if m < 2 or n < 2:
        raise ValueError("DeLong interval requires at least two per class")
    # A[i,j] = 1 if case score exceeds control score; ties contribute one half.
    diff = pos[:, None] - neg[None, :]
    A = (diff > 0).astype(float) + 0.5 * (diff == 0).astype(float)
    auc = float(A.mean())
    v10 = A.mean(axis=1)
    v01 = A.mean(axis=0)
    var = np.var(v10, ddof=1) / m + np.var(v01, ddof=1) / n
    se = float(np.sqrt(var))
    z = norm.ppf(1 - alpha_conf / 2)
    lo = max(0.0, auc - z * se)
    hi = min(1.0, auc + z * se)
    return auc, lo, hi, se


def average_ranks(x):
    return scipy.stats.rankdata(np.asarray(x, dtype=float), method="average")


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(adj, 0, 1)
    return out


def load_cohort(cohort):
    d = pd.read_csv(IN / f"{cohort}_expression.tsv", sep="\t")
    expected = ["sample", "label"] + GENES + ["HTR2B", "CCR2", "DRD1", "NUDT1"]
    if set(d.columns) != set(expected) or len(d.columns) != len(expected):
        raise AssertionError(f"{cohort}: unexpected columns {list(d.columns)}")
    d = d[expected].copy()
    if d["sample"].duplicated().any():
        raise AssertionError(f"{cohort}: duplicate sample identifiers")
    if not set(d["label"].unique()).issubset({0, 1}):
        raise AssertionError(f"{cohort}: labels must be 0/1")
    if not np.isfinite(d[GENES].to_numpy(dtype=float)).all():
        raise AssertionError(f"{cohort}: nonfinite expression")
    return d


data = {co: load_cohort(co) for co in ALL_COHORTS}
expected_counts = {
    TRAIN: (31, 28),
    "GSE126848": (14, 16),
    "GSE130970": (4, 42),
    "GSE48452": (14, 18),
}
for co, d in data.items():
    obs = (int((d.label == 0).sum()), int((d.label == 1).sum()))
    if obs != expected_counts[co]:
        raise AssertionError(f"{co}: unexpected counts {obs}")

train = data[TRAIN]
Xtr = train[GENES].to_numpy(float)
ytr = train["label"].to_numpy(int)


def new_mlp(alpha):
    return MLPClassifier(alpha=float(alpha), **MLP_ARGS)


# ---------------------------------------------------------------------------
# 1. Training-only repeated stratified CV for the L2 penalty.
#    StandardScaler is refitted inside each training fold only.
# ---------------------------------------------------------------------------
cv = RepeatedStratifiedKFold(
    n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=SEED
)
fold_rows = []
for k, (fit_idx, test_idx) in enumerate(cv.split(Xtr, ytr)):
    for alpha in ALPHAS:
        scaler = StandardScaler().fit(Xtr[fit_idx])
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            model = new_mlp(alpha)
            model.fit(scaler.transform(Xtr[fit_idx]), ytr[fit_idx])
        prob = model.predict_proba(scaler.transform(Xtr[test_idx]))[:, 1]
        yv = ytr[test_idx]
        fold_rows.append(
            dict(
                repeat=k // N_SPLITS + 1,
                fold=k % N_SPLITS + 1,
                alpha=alpha,
                n_test=len(yv),
                auc=roc_auc_score(yv, prob),
                log_loss=log_loss(yv, prob, labels=[0, 1]),
                brier=np.mean((prob - yv) ** 2),
                n_iter=model.n_iter_,
            )
        )

fold = pd.DataFrame(fold_rows)
fold.to_csv(OUT / "cv_fold_metrics.tsv", sep="\t", index=False, float_format="%.10g")

cv_summary = (
    fold.groupby("alpha", sort=True)
    .agg(
        n_fits=("auc", "size"),
        auc_mean=("auc", "mean"),
        auc_sd=("auc", "std"),
        auc_median=("auc", "median"),
        auc_q25=("auc", lambda x: x.quantile(0.25)),
        auc_q75=("auc", lambda x: x.quantile(0.75)),
        log_loss_mean=("log_loss", "mean"),
        log_loss_sd=("log_loss", "std"),
        brier_mean=("brier", "mean"),
        n_iter_mean=("n_iter", "mean"),
    )
    .reset_index()
)
cv_summary["auc_sem"] = cv_summary["auc_sd"] / np.sqrt(cv_summary["n_fits"])
cv_summary["log_loss_sem"] = cv_summary["log_loss_sd"] / np.sqrt(cv_summary["n_fits"])
# Selection objective: lowest mean log loss (proper scoring rule).
best_idx = cv_summary["log_loss_mean"].idxmin()
alpha = float(cv_summary.loc[best_idx, "alpha"])
cv_summary["selected_by_log_loss"] = np.isclose(cv_summary["alpha"], alpha)
cv_summary.to_csv(OUT / "cv_results.tsv", sep="\t", index=False, float_format="%.10g")

# ---------------------------------------------------------------------------
# 2. Refit the single selected network on all training samples.
# ---------------------------------------------------------------------------
scaler = StandardScaler().fit(Xtr)
Ztr = scaler.transform(Xtr)
model = new_mlp(alpha)
with warnings.catch_warnings():
    warnings.simplefilter("error", ConvergenceWarning)
    model.fit(Ztr, ytr)
if list(model.classes_) != [0, 1]:
    raise AssertionError("class encoding mismatch")
if model.out_activation_ != "logistic":
    raise AssertionError("unexpected output activation")
train_prob = model.predict_proba(Ztr)[:, 1]
W0, W1 = model.coefs_[0], model.coefs_[1]
b0, b1 = model.intercepts_[0], model.intercepts_[1]
n_parameters = int(W0.size + b0.size + W1.size + b1.size)
if n_parameters != 11:
    raise AssertionError("unexpected parameter count")

# ---------------------------------------------------------------------------
# 3. Input standardisation and frozen-model predictions in every cohort.
# ---------------------------------------------------------------------------
pred_frames, z_frames, perf_rows, roc_rows = [], [], [], []
for co in ALL_COHORTS:
    d = data[co]
    if co == TRAIN:
        role = "training_apparent"
        set_label = "Training"
        z = Ztr.copy()
        mu, sd = scaler.mean_, scaler.scale_
    else:
        role = (
            "external_validation_primary"
            if co == PRIMARY
            else "external_validation_secondary"
        )
        set_label = "Primary validation" if co == PRIMARY else "Secondary validation"
        cfg_scaler = StandardScaler().fit(d[GENES].to_numpy(float))
        z = cfg_scaler.transform(d[GENES].to_numpy(float))
        mu, sd = cfg_scaler.mean_, cfg_scaler.scale_
    prob = model.predict_proba(z)[:, 1]
    y = d["label"].to_numpy(int)
    auc, lo, hi, se = delong_auc_ci(y, prob)
    perf_rows.append(
        dict(
            cohort=co,
            set_label=set_label,
            role=role,
            n=len(d),
            n_control=int((y == 0).sum()),
            n_case=int((y == 1).sum()),
            auc=auc,
            ci_low=lo,
            ci_high=hi,
            delong_se=se,
            log_loss=log_loss(y, prob, labels=[0, 1]),
            brier=np.mean((prob - y) ** 2),
            probability_min=float(prob.min()),
            probability_max=float(prob.max()),
            standardisation_mean_MGLL=float(mu[0]),
            standardisation_sd_MGLL=float(sd[0]),
            standardisation_mean_CHRNB1=float(mu[1]),
            standardisation_sd_CHRNB1=float(sd[1]),
            standardisation_mean_USP30=float(mu[2]),
            standardisation_sd_USP30=float(sd[2]),
        )
    )
    pred_frames.append(
        pd.DataFrame(
            dict(
                cohort=co,
                set_label=set_label,
                role=role,
                sample=d["sample"],
                label=y,
                ann_probability=prob,
            )
        )
    )
    zdf = pd.DataFrame(z, columns=[f"z_{g}" for g in GENES])
    zdf.insert(0, "sample", d["sample"].values)
    zdf.insert(0, "cohort", co)
    zdf.insert(0, "role", role)
    zdf["ann_probability"] = prob
    z_frames.append(zdf)
    fpr, tpr, thresholds = roc_curve(y, prob, pos_label=1, drop_intermediate=False)
    for i, (f, t, th) in enumerate(zip(fpr, tpr, thresholds)):
        roc_rows.append(
            dict(
                cohort=co,
                set_label=set_label,
                role=role,
                point_index=i,
                fpr=f,
                tpr=t,
                threshold=th,
                auc=auc,
            )
        )

perf = pd.DataFrame(perf_rows)
perf.to_csv(OUT / "model_performance.tsv", sep="\t", index=False, float_format="%.10g")
pd.concat(pred_frames, ignore_index=True).to_csv(
    OUT / "ann_predictions.tsv", sep="\t", index=False, float_format="%.10g"
)
pd.concat(z_frames, ignore_index=True).to_csv(
    OUT / "ann_inputs_z.tsv", sep="\t", index=False, float_format="%.10g"
)
pd.DataFrame(roc_rows).to_csv(
    OUT / "roc_curve_points.tsv", sep="\t", index=False, float_format="%.10g"
)

# Pooled-score summaries are secondary only. They are not used for model choice.
allp = pd.concat(pred_frames, ignore_index=True)
pooled_rows = []
for name, cohs in {
    "RNAseq_primary_plus_GSE130970": [PRIMARY, "GSE130970"],
    "All_three_external": EXTERNAL,
}.items():
    z = allp[allp.cohort.isin(cohs)]
    auc, lo, hi, se = delong_auc_ci(z.label.values, z.ann_probability.values)
    pooled_rows.append(
        dict(subset=name, cohorts="+".join(cohs), n=len(z), auc=auc, ci_low=lo, ci_high=hi)
    )
pd.DataFrame(pooled_rows).to_csv(
    OUT / "pooled_score_sensitivity.tsv", sep="\t", index=False, float_format="%.10g"
)

# ---------------------------------------------------------------------------
# 4. Expression summaries: exact two-sided Mann-Whitney U, BH within cohort.
# ---------------------------------------------------------------------------
expr_rows, long_frames = [], []
for co in ALL_COHORTS:
    d = data[co]
    local = []
    for g in GENES:
        c = d.loc[d.label == 0, g].to_numpy(float)
        k = d.loc[d.label == 1, g].to_numpy(float)
        res = mannwhitneyu(k, c, alternative="two-sided", method="asymptotic", use_continuity=True)
        local.append(
            dict(
                cohort=co,
                role=perf.loc[perf.cohort == co, "role"].iloc[0],
                gene=g,
                n_control=len(c),
                n_case=len(k),
                control_mean=float(c.mean()),
                control_sd=float(c.std(ddof=1)),
                control_median=float(np.median(c)),
                control_q25=float(np.quantile(c, 0.25)),
                control_q75=float(np.quantile(c, 0.75)),
                case_mean=float(k.mean()),
                case_sd=float(k.std(ddof=1)),
                case_median=float(np.median(k)),
                case_q25=float(np.quantile(k, 0.25)),
                case_q75=float(np.quantile(k, 0.75)),
                mean_difference_case_minus_control=float(k.mean() - c.mean()),
                median_difference_case_minus_control=float(np.median(k) - np.median(c)),
                mann_whitney_U_case_vs_control=float(res.statistic),
                p_two_sided=float(res.pvalue),
            )
        )
        ld = d[["sample", "label"]].copy()
        ld.insert(0, "cohort", co)
        ld.insert(1, "role", perf.loc[perf.cohort == co, "role"].iloc[0])
        ld["gene"] = g
        ld["expression"] = d[g].to_numpy(float)
        long_frames.append(ld)
    local_p = bh_adjust([x["p_two_sided"] for x in local])
    for x, q in zip(local, local_p):
        x["bh_q_within_cohort_3_genes"] = float(q)
        expr_rows.append(x)
expr = pd.DataFrame(expr_rows)
expr.to_csv(OUT / "expression_summary.tsv", sep="\t", index=False, float_format="%.10g")
pd.concat(long_frames, ignore_index=True).to_csv(
    OUT / "expression_long.tsv", sep="\t", index=False, float_format="%.10g"
)

# ---------------------------------------------------------------------------
# 5. Explicit parameter table and machine-readable configuration.
# ---------------------------------------------------------------------------
edges = []


def add_edge(source, target, kind, weight):
    edges.append(dict(source=source, target=target, kind=kind, weight=float(weight)))


for j, h in enumerate(["H1", "H2"]):
    for i, g in enumerate(GENES):
        add_edge(g, h, "input_to_hidden", W0[i, j])
    add_edge("b_h", h, "hidden_bias", b0[j])
for j, h in enumerate(["H1", "H2"]):
    add_edge(h, "Output", "hidden_to_output", W1[j, 0])
add_edge("b_out", "Output", "output_bias", b1[0])
weights = pd.DataFrame(edges)
weights["sign"] = np.where(weights.weight >= 0, "positive", "negative")
weights.to_csv(OUT / "model_weights.tsv", sep="\t", index=False, float_format="%.12g")

cv_sel = cv_summary.loc[best_idx].to_dict()
perf_d = perf.set_index("cohort")
config = dict(
    created_utc=datetime.now(timezone.utc).isoformat(),
    python=platform.python_version(),
    numpy=np.__version__,
    pandas=pd.__version__,
    scipy=scipy.__version__,
    scikit_learn=sklearn.__version__,
    random_seed=SEED,
    genes=GENES,
    model_class="sklearn.neural_network.MLPClassifier",
    architecture="3–2–1",
    input_nodes=3,
    hidden_layer_sizes=list(HIDDEN),
    hidden_activation="logistic",
    output_activation=model.out_activation_,
    output_nodes=1,
    solver="lbfgs",
    penalty="L2",
    alpha=alpha,
    alpha_grid=ALPHAS,
    selection_objective="minimum mean log loss over training-only 5-fold x 20-repeat stratified CV",
    max_iter=MLP_ARGS["max_iter"],
    tol=MLP_ARGS["tol"],
    n_iter_no_change=MLP_ARGS["n_iter_no_change"],
    final_n_iter=int(model.n_iter_),
    final_sklearn_loss=float(model.loss_),
    n_parameters=n_parameters,
    train_standardisation_mean=dict(zip(GENES, map(float, scaler.mean_))),
    train_standardisation_sd=dict(zip(GENES, map(float, scaler.scale_))),
    cv_selected=cv_sel,
    weights_input_to_hidden=dict(
        H1=dict(zip(GENES, map(float, W0[:, 0]))),
        H2=dict(zip(GENES, map(float, W0[:, 1]))),
    ),
    hidden_biases=dict(H1=float(b0[0]), H2=float(b0[1])),
    weights_hidden_to_output=dict(H1=float(W1[0, 0]), H2=float(W1[1, 0])),
    output_bias=float(b1[0]),
)
(OUT / "model_config.json").write_text(json.dumps(config, ensure_ascii=False, indent=2), encoding="utf-8")

manifest = dict(
    created_utc=config["created_utc"],
    input_files={p.name: dict(bytes=p.stat().st_size, sha256=sha256(p)) for p in sorted(IN.glob("*.tsv"))},
)
(OUT / "analysis_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

print("Selected alpha:", alpha, "| final n_iter:", model.n_iter_, "| parameters:", n_parameters)
print(cv_summary.to_string(index=False))
print(perf[["cohort", "role", "n_control", "n_case", "auc", "ci_low", "ci_high", "log_loss", "brier"]].to_string(index=False))
print(pd.DataFrame(pooled_rows).to_string(index=False))
print(expr[["cohort", "gene", "mean_difference_case_minus_control", "p_two_sided", "bh_q_within_cohort_3_genes"]].to_string(index=False))
print(weights.to_string(index=False))
