"""Step 5 - Influenza vs Bacterial classifier from whole-blood expression.

Leakage control
---------------
* Features start from RAW counts. Every data-dependent step lives inside a
  scikit-learn Pipeline and is therefore fit on training folds only:
      log2-CPM (per-sample, no cross-sample information)
      -> expression filter (fit on training samples)
      -> univariate gene selection, SelectKBest(f_classif, k) (training only)
      -> StandardScaler -> model
* DE results from differential_expression.py (fit on all samples) are NOT
  used to pick features; they are joined to the output tables only for
  interpretation after evaluation.

Evaluation
----------
1. Hold-out: stratified 70/30 split. Hyper-parameters (k, C / max_features)
   tuned by inner stratified CV on the training set only; the test set is
   scored once. ROC-AUC (bootstrap 95% CI - degenerate when separation is
   perfect), exact Clopper-Pearson 95% CI on accuracy, confusion matrix,
   sensitivity, specificity.
2. Nested repeated CV on all samples (outer 5-fold x 10 repeats, inner 4-fold
   grid search) - the more stable performance estimate for n = 40.
3. Label-permutation test (fixed hyper-parameters) to show the AUC is not
   achievable by chance.
4. Baselines under the same nested CV: age only, age + sex. The bacterial
   cohort is much older, so these quantify how much of the separation a
   non-transcriptomic confounder could explain.
5. Interpretation: a final model refit on all samples gives gene
   coefficients; selection frequency across outer folds measures stability.

Run:  python src/classifier.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402
import common  # noqa: E402

from scipy.stats import binomtest, spearmanr  # noqa: E402
from sklearn.base import BaseEstimator, TransformerMixin, clone  # noqa: E402
from sklearn.ensemble import RandomForestClassifier  # noqa: E402
from sklearn.feature_selection import SelectKBest, f_classif  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import (accuracy_score, balanced_accuracy_score,  # noqa: E402
                             confusion_matrix, roc_auc_score, roc_curve)
from sklearn.model_selection import (GridSearchCV, RepeatedStratifiedKFold,  # noqa: E402
                                     StratifiedKFold, permutation_test_score,
                                     train_test_split)
from sklearn.pipeline import Pipeline  # noqa: E402
from sklearn.preprocessing import OneHotEncoder, StandardScaler  # noqa: E402
from sklearn.compose import ColumnTransformer  # noqa: E402

FPR_GRID = np.linspace(0, 1, 101)


# ---------------------------------------------------------------------------
# Transformers (fit on training data only when used inside a Pipeline)
# ---------------------------------------------------------------------------
class LogCPM(BaseEstimator, TransformerMixin):
    """Per-sample log2(CPM + 1). Stateless: uses no information from other samples."""

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        X = np.asarray(X, dtype=float)
        lib = X.sum(axis=1, keepdims=True)
        return np.log2(X / lib * 1e6 + 1.0)


class ExpressedFilter(BaseEstimator, TransformerMixin):
    """Keep genes with log2CPM > `min_log_cpm` in >= `min_frac` of TRAINING samples."""

    def __init__(self, min_log_cpm: float = 1.0, min_frac: float = 0.3):
        self.min_log_cpm = min_log_cpm
        self.min_frac = min_frac

    def fit(self, X, y=None):
        X = np.asarray(X)
        self.mask_ = (X > self.min_log_cpm).mean(axis=0) >= self.min_frac
        return self

    def transform(self, X):
        return np.asarray(X)[:, self.mask_]


def expression_pipeline(model) -> Pipeline:
    return Pipeline([
        ("logcpm", LogCPM()),
        ("expressed", ExpressedFilter()),
        ("select", SelectKBest(f_classif)),
        ("scale", StandardScaler()),
        ("model", model),
    ])


def model_specs() -> dict:
    rs = C.RANDOM_STATE
    return {
        "Logistic regression": (
            expression_pipeline(LogisticRegression(max_iter=5000, class_weight="balanced")),
            {"select__k": [10, 50, 200, 1000], "model__C": [0.01, 0.1, 1.0, 10.0]},
        ),
        "Random forest": (
            expression_pipeline(RandomForestClassifier(
                n_estimators=300, class_weight="balanced", random_state=rs, n_jobs=1)),
            {"select__k": [50, 200, 1000], "model__max_features": ["sqrt", 0.3]},
        ),
    }


def baseline_specs() -> dict:
    """Non-transcriptomic baselines on metadata columns [age, sex]."""
    age_only = Pipeline([
        ("cols", ColumnTransformer([("age", StandardScaler(), [0])])),
        ("model", LogisticRegression(max_iter=1000, class_weight="balanced")),
    ])
    age_sex = Pipeline([
        ("cols", ColumnTransformer([("age", StandardScaler(), [0]),
                                    ("sex", OneHotEncoder(drop="if_binary"), [1])])),
        ("model", LogisticRegression(max_iter=1000, class_weight="balanced")),
    ])
    grid = {"model__C": [0.01, 0.1, 1.0, 10.0]}
    return {"Age only (baseline)": (age_only, grid), "Age + sex (baseline)": (age_sex, grid)}


# ---------------------------------------------------------------------------
# Metrics helpers
# ---------------------------------------------------------------------------
def binary_metrics(y_true, proba, threshold=0.5) -> dict:
    pred = (proba >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_true, pred, labels=[0, 1]).ravel()
    return {
        "roc_auc": roc_auc_score(y_true, proba),
        "accuracy": accuracy_score(y_true, pred),
        "balanced_accuracy": balanced_accuracy_score(y_true, pred),
        "sensitivity_influenza": tp / (tp + fn) if tp + fn else np.nan,
        "specificity_bacterial": tn / (tn + fp) if tn + fp else np.nan,
        "TP": int(tp), "FN": int(fn), "TN": int(tn), "FP": int(fp),
    }


def bootstrap_auc_ci(y, p, n=2000, seed=C.RANDOM_STATE):
    rng = np.random.default_rng(seed)
    y, p = np.asarray(y), np.asarray(p)
    aucs = []
    for _ in range(n):
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) < 2:
            continue
        aucs.append(roc_auc_score(y[idx], p[idx]))
    return np.percentile(aucs, [2.5, 97.5])


def interp_roc(y, p):
    fpr, tpr, _ = roc_curve(y, p)
    t = np.interp(FPR_GRID, fpr, tpr)
    t[0] = 0.0
    return t


# ---------------------------------------------------------------------------
# Evaluation procedures
# ---------------------------------------------------------------------------
def holdout(X, y, specs, gene_ids=None):
    idx = np.arange(len(y))
    tr, te = train_test_split(idx, test_size=C.TEST_SIZE, stratify=y,
                              random_state=C.RANDOM_STATE)
    inner = StratifiedKFold(C.INNER_FOLDS, shuffle=True, random_state=C.RANDOM_STATE)
    rows, preds, rocs = [], [], {}
    for name, (pipe, grid) in specs.items():
        gs = GridSearchCV(pipe, grid, cv=inner, scoring="roc_auc", n_jobs=-1, refit=True)
        gs.fit(X[tr], y[tr])
        p = gs.predict_proba(X[te])[:, 1]
        m = binary_metrics(y[te], p)
        lo, hi = bootstrap_auc_ci(y[te], p)   # degenerate (1-1) under perfect separation
        n_correct = m["TP"] + m["TN"]
        acc_ci = binomtest(n_correct, len(te)).proportion_ci(confidence_level=0.95, method="exact")
        rows.append({"model": name, **m, "auc_95ci_low": lo, "auc_95ci_high": hi,
                     "n_correct": n_correct,
                     "accuracy_95ci_low_exact": acc_ci.low, "accuracy_95ci_high_exact": acc_ci.high,
                     "n_train": len(tr), "n_test": len(te),
                     "inner_cv_auc": gs.best_score_, "best_params": json.dumps(gs.best_params_)})
        fpr, tpr, _ = roc_curve(y[te], p)
        rocs[name] = {"fpr": fpr.tolist(), "tpr": tpr.tolist()}
        preds.append(pd.DataFrame({"model": name, "sample_index": te, "y_true": y[te], "proba_influenza": p}))
    return pd.DataFrame(rows), pd.concat(preds), rocs, te


def nested_cv(X, y, specs, gene_ids=None):
    outer = RepeatedStratifiedKFold(n_splits=C.OUTER_FOLDS, n_repeats=C.OUTER_REPEATS,
                                    random_state=C.RANDOM_STATE)
    fold_rows, summary_rows, curves = [], [], {}
    selection = {}
    for name, (pipe, grid) in specs.items():
        oof = np.full((C.OUTER_REPEATS, len(y)), np.nan)
        tprs = []
        sel_counts = np.zeros(len(gene_ids)) if gene_ids is not None else None
        for f, (tr, te) in enumerate(outer.split(X, y)):
            rep = f // C.OUTER_FOLDS
            inner = StratifiedKFold(C.INNER_FOLDS, shuffle=True, random_state=C.RANDOM_STATE + f)
            gs = GridSearchCV(clone(pipe), grid, cv=inner, scoring="roc_auc", n_jobs=-1)
            gs.fit(X[tr], y[tr])
            p = gs.predict_proba(X[te])[:, 1]
            oof[rep, te] = p
            tprs.append(interp_roc(y[te], p))
            fold_rows.append({"model": name, "repeat": rep, "fold": f % C.OUTER_FOLDS,
                              "n_test": len(te), "auc": roc_auc_score(y[te], p),
                              "best_params": json.dumps(gs.best_params_)})
            if sel_counts is not None and "expressed" in gs.best_estimator_.named_steps:
                be = gs.best_estimator_
                expr_idx = np.where(be.named_steps["expressed"].mask_)[0]
                chosen = expr_idx[be.named_steps["select"].get_support()]
                sel_counts[chosen] += 1
        rep_metrics = pd.DataFrame([binary_metrics(y, oof[r]) for r in range(C.OUTER_REPEATS)])
        fold_auc = pd.DataFrame([r for r in fold_rows if r["model"] == name])["auc"]
        summary_rows.append({
            "model": name,
            "auc_mean_over_repeats": rep_metrics["roc_auc"].mean(),
            "auc_sd_over_repeats": rep_metrics["roc_auc"].std(),
            "auc_mean_over_folds": fold_auc.mean(),
            "auc_sd_over_folds": fold_auc.std(),
            "accuracy_mean": rep_metrics["accuracy"].mean(),
            "balanced_accuracy_mean": rep_metrics["balanced_accuracy"].mean(),
            "sensitivity_mean": rep_metrics["sensitivity_influenza"].mean(),
            "specificity_mean": rep_metrics["specificity_bacterial"].mean(),
            "TP_mean": rep_metrics["TP"].mean(), "FN_mean": rep_metrics["FN"].mean(),
            "TN_mean": rep_metrics["TN"].mean(), "FP_mean": rep_metrics["FP"].mean(),
            "n_outer_fits": C.OUTER_FOLDS * C.OUTER_REPEATS,
        })
        tprs = np.array(tprs)
        curves[name] = {"fpr": FPR_GRID.tolist(), "tpr_mean": tprs.mean(0).tolist(),
                        "tpr_sd": tprs.std(0).tolist()}
        if sel_counts is not None:
            selection[name] = sel_counts / (C.OUTER_FOLDS * C.OUTER_REPEATS)
        print(f"  {name:<24} nested-CV AUC = {summary_rows[-1]['auc_mean_over_repeats']:.3f} "
              f"+/- {summary_rows[-1]['auc_sd_over_repeats']:.3f}")
    return pd.DataFrame(summary_rows), pd.DataFrame(fold_rows), curves, selection


def main() -> None:
    counts, meta, ann = common.load_processed(qc_pass_only=True)
    keep = meta["group"].isin([C.CLASSIFIER_POSITIVE, C.CLASSIFIER_NEGATIVE])
    meta = meta.loc[keep]
    counts = counts.loc[:, meta.index]
    counts = counts.loc[counts.sum(axis=1) > 0]   # label-free: drop all-zero genes
    X = counts.T.values.astype(float)
    y = (meta["group"].astype(str) == C.CLASSIFIER_POSITIVE).astype(int).values
    gene_ids = counts.index.to_numpy()
    print(f"Classifier: {C.CLASSIFIER_POSITIVE} (1, n={y.sum()}) vs "
          f"{C.CLASSIFIER_NEGATIVE} (0, n={(1-y).sum()}); {X.shape[1]:,} input genes")

    specs = model_specs()

    # ---- 1. Hold-out ------------------------------------------------------
    print("\n[1] Hold-out evaluation (70/30 stratified split)")
    ho, ho_pred, ho_roc, te = holdout(X, y, specs)
    ho_pred["sample_id"] = meta.index[ho_pred["sample_index"]]
    ho.to_csv(C.TABLES_DIR / "classifier_holdout_metrics.csv", index=False)
    ho_pred.to_csv(C.TABLES_DIR / "classifier_holdout_predictions.csv", index=False)
    print(ho[["model", "roc_auc", "auc_95ci_low", "auc_95ci_high", "accuracy",
              "sensitivity_influenza", "specificity_bacterial", "TP", "FN", "TN", "FP",
              "best_params"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # ---- 2. Nested repeated CV --------------------------------------------
    print(f"\n[2] Nested CV (outer {C.OUTER_FOLDS}-fold x {C.OUTER_REPEATS} repeats, "
          f"inner {C.INNER_FOLDS}-fold)")
    cv_sum, cv_folds, curves, selection = nested_cv(X, y, specs, gene_ids)

    # Baselines on metadata only, same outer splits
    Xmeta = np.column_stack([meta["age"].values.astype(float),
                             meta["sex"].astype(str).values]).astype(object)
    b_sum, b_folds, b_curves, _ = nested_cv(Xmeta, y, baseline_specs(), None)
    cv_sum = pd.concat([cv_sum, b_sum], ignore_index=True)
    cv_folds = pd.concat([cv_folds, b_folds], ignore_index=True)
    curves.update(b_curves)

    # A-priori signature (no training): type-I IFN score as a single feature
    ifn = pd.read_csv(C.TABLES_DIR / "interferon_score.csv", index_col=0).loc[meta.index, "ifn_score"]
    ifn_auc = roc_auc_score(y, ifn.values)
    cv_sum = pd.concat([cv_sum, pd.DataFrame([{
        "model": "Type-I IFN score (untrained, a priori gene set)",
        "auc_mean_over_repeats": ifn_auc, "auc_sd_over_repeats": np.nan}])], ignore_index=True)
    print(f"  {'Type-I IFN score':<24} AUC (all samples, no fitting) = {ifn_auc:.3f}")

    cv_sum.to_csv(C.TABLES_DIR / "classifier_nested_cv_metrics.csv", index=False)
    cv_folds.to_csv(C.TABLES_DIR / "classifier_nested_cv_folds.csv", index=False)

    # ---- 3. Permutation test ---------------------------------------------
    print(f"\n[3] Label-permutation test ({C.N_PERMUTATIONS} permutations, "
          "logistic regression, k=50, C=1)")
    perm_pipe = expression_pipeline(LogisticRegression(max_iter=5000, C=1.0, class_weight="balanced"))
    perm_pipe.set_params(select__k=50)
    score, perm_scores, pval = permutation_test_score(
        perm_pipe, X, y, scoring="roc_auc",
        cv=StratifiedKFold(C.OUTER_FOLDS, shuffle=True, random_state=C.RANDOM_STATE),
        n_permutations=C.N_PERMUTATIONS, n_jobs=-1, random_state=C.RANDOM_STATE)
    perm = pd.DataFrame([{"observed_cv_auc": score, "perm_auc_mean": perm_scores.mean(),
                          "perm_auc_95pct": np.percentile(perm_scores, 95),
                          "n_permutations": C.N_PERMUTATIONS, "p_value": pval}])
    perm.to_csv(C.TABLES_DIR / "classifier_permutation_test.csv", index=False)
    print(perm.to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    # ---- 4. Final models for interpretation -------------------------------
    print("\n[4] Refit on all samples for interpretation (not for performance)")
    de = pd.read_csv(C.TABLES_DIR / "DE_Influenza_vs_Bacterial_full.csv", index_col=0)
    inner = StratifiedKFold(C.INNER_FOLDS, shuffle=True, random_state=C.RANDOM_STATE)
    lr_pipe, lr_grid = specs["Logistic regression"]
    gs = GridSearchCV(lr_pipe, lr_grid, cv=inner, scoring="roc_auc", n_jobs=-1).fit(X, y)
    be = gs.best_estimator_
    expr_idx = np.where(be.named_steps["expressed"].mask_)[0]
    chosen = gene_ids[expr_idx[be.named_steps["select"].get_support()]]
    coefs = be.named_steps["model"].coef_.ravel()
    top = pd.DataFrame({"gene_id": chosen, "lr_coefficient": coefs})
    top["higher_in"] = np.where(top["lr_coefficient"] > 0, C.CLASSIFIER_POSITIVE, C.CLASSIFIER_NEGATIVE)
    sel = pd.Series(selection["Logistic regression"], index=gene_ids, name="selection_freq_nested_cv")
    top = top.join(sel, on="gene_id")
    top = top.join(ann[["label", "name"]], on="gene_id").rename(columns={"label": "symbol", "name": "gene_name"})
    top = top.join(de[["log2FoldChange", "padj"]].add_prefix("DE_"), on="gene_id")

    # Confound check: are the discriminating genes age-associated *within* the
    # bacterial group (ages 33-87)? (Healthy/Influenza ages are too narrow.)
    bac = meta[meta["group"].astype(str) == C.CLASSIFIER_NEGATIVE]
    lcpm = common.log_cpm(counts.loc[top["gene_id"], bac.index])
    rho_p = [spearmanr(lcpm.loc[g].values, bac["age"].values) for g in top["gene_id"]]
    top["age_rho_within_bacterial"] = [r.statistic for r in rho_p]
    top["age_p_within_bacterial"] = [r.pvalue for r in rho_p]
    top = top.reindex(top["lr_coefficient"].abs().sort_values(ascending=False).index)
    cols = ["symbol", "gene_id", "lr_coefficient", "higher_in", "selection_freq_nested_cv",
            "DE_log2FoldChange", "DE_padj", "age_rho_within_bacterial", "age_p_within_bacterial",
            "gene_name"]
    top[cols].to_csv(C.TABLES_DIR / "classifier_top_genes.csv", index=False)
    print(f"  final LR params: {gs.best_params_}; {len(top)} genes")
    print(top[cols[:7]].head(20).to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    # Most stable genes across all 50 outer fits (independent of the final refit)
    stable = sel.sort_values(ascending=False).head(50).to_frame()
    stable = stable.join(ann[["label"]]).rename(columns={"label": "symbol"})
    stable = stable.join(de[["log2FoldChange", "padj"]].add_prefix("DE_"))
    stable.index.name = "gene_id"
    stable.to_csv(C.TABLES_DIR / "classifier_stable_genes.csv")

    rf_pipe, rf_grid = specs["Random forest"]
    gs_rf = GridSearchCV(rf_pipe, rf_grid, cv=inner, scoring="roc_auc", n_jobs=-1).fit(X, y)
    be = gs_rf.best_estimator_
    expr_idx = np.where(be.named_steps["expressed"].mask_)[0]
    chosen = gene_ids[expr_idx[be.named_steps["select"].get_support()]]
    imp = pd.DataFrame({"gene_id": chosen,
                        "rf_importance": be.named_steps["model"].feature_importances_})
    imp = imp.join(ann[["label"]], on="gene_id").rename(columns={"label": "symbol"})
    imp = imp.sort_values("rf_importance", ascending=False)
    imp.head(100).to_csv(C.TABLES_DIR / "classifier_rf_importance.csv", index=False)

    with open(C.TABLES_DIR / "classifier_roc_curves.json", "w") as fh:
        json.dump({"nested_cv": curves, "holdout": ho_roc,
                   "permutation": {"observed": score, "null": perm_scores.tolist()}}, fh)
    print("\nClassifier done.")


if __name__ == "__main__":
    main()
