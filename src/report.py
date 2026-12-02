"""Step 7 - Build results/REPORT.md (and key_numbers.json) from pipeline outputs.

Every number in the report is read from files in results/tables/ written by
the earlier steps - nothing is typed in by hand. Also derives three gene
signature tables:

  gene_signature_influenza_specific.csv   up in Influenza vs Healthy AND vs Bacterial
  gene_signature_bacterial_specific.csv   up in Bacterial vs Healthy AND vs Influenza
  gene_signature_shared_infection.csv     DEG in both infection-vs-Healthy contrasts,
                                          same direction

Run:  python src/report.py
"""
from __future__ import annotations

import json
import re
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

T = C.TABLES_DIR
FIG = "figures"   # relative to results/


def fmt_p(v) -> str:
    if pd.isna(v):
        return "NA"
    return f"{v:.1e}" if v < 1e-3 else f"{v:.3f}"


def md(df: pd.DataFrame) -> str:
    return df.to_markdown(index=False)


def load_de(name: str) -> pd.DataFrame:
    return pd.read_csv(T / f"DE_{name}_full.csv", index_col=0)


def top_genes_table(res: pd.DataFrame, up: bool, n=20) -> pd.DataFrame:
    d = res[res["is_DEG"] & ((res["log2FoldChange"] > 0) if up else (res["log2FoldChange"] < 0))]
    d = d[~d["symbol"].astype(str).str.startswith("ENSG")].nsmallest(n, "padj")
    return pd.DataFrame({
        "Gene": d["symbol"].values,
        "Description": d["gene_name"].fillna("").str.slice(0, 48).values,
        "log2FC": d["log2FoldChange"].round(2).values,
        "padj": [fmt_p(v) for v in d["padj"]],
        "baseMean": d["baseMean"].round(0).astype(int).values,
    })


def signatures(fh, fb, ib):
    def deg(res, sign):
        return res[res["is_DEG"] & (np.sign(res["log2FoldChange"]) == sign)]

    flu = deg(fh, 1).index.intersection(deg(ib, 1).index)
    bac = deg(fb, 1).index.intersection(deg(ib, -1).index)
    shared_up = deg(fh, 1).index.intersection(deg(fb, 1).index)
    shared_dn = deg(fh, -1).index.intersection(deg(fb, -1).index)

    def build(ids, cols):
        out = pd.DataFrame(index=ids)
        out["symbol"] = fh.loc[ids, "symbol"]
        for label, res in cols:
            out[f"log2FC_{label}"] = res.loc[ids, "log2FoldChange"].round(3)
            out[f"padj_{label}"] = res.loc[ids, "padj"]
        out["gene_name"] = fh.loc[ids, "gene_name"]
        out.index.name = "gene_id"
        return out

    s_flu = build(flu, [("FluVsHealthy", fh), ("FluVsBact", ib)])
    s_flu = s_flu.sort_values("padj_FluVsBact")
    s_bac = build(bac, [("BactVsHealthy", fb), ("FluVsBact", ib)])
    s_bac = s_bac.sort_values("padj_FluVsBact")
    s_sh = build(shared_up.append(shared_dn), [("FluVsHealthy", fh), ("BactVsHealthy", fb)])
    s_sh["direction_vs_healthy"] = np.where(s_sh["log2FC_FluVsHealthy"] > 0, "up", "down")
    s_sh["max_padj"] = s_sh[["padj_FluVsHealthy", "padj_BactVsHealthy"]].max(axis=1)
    s_sh = s_sh.sort_values("max_padj")
    s_flu.to_csv(T / "gene_signature_influenza_specific.csv")
    s_bac.to_csv(T / "gene_signature_bacterial_specific.csv")
    s_sh.to_csv(T / "gene_signature_shared_infection.csv")
    return s_flu, s_bac, s_sh, len(shared_up), len(shared_dn)


def sig_md(df, cols, n=25):
    d = df[~df["symbol"].astype(str).str.startswith("ENSG")].head(n)
    out = pd.DataFrame({"Gene": d["symbol"].values})
    for c, label in cols:
        if c.startswith("padj"):
            out[label] = [fmt_p(v) for v in d[c]]
        else:
            out[label] = d[c].round(2).values
    out["Description"] = d["gene_name"].fillna("").str.slice(0, 44).values
    return md(out)


def clean_term(t: str) -> str:
    return re.sub(r"\s*(R-HSA-\d+|\(GO:\d+\))$", "", t)


def enrichment_md(name, direction, n=10):
    p = T / f"enrichment_{name}.csv"
    if not p.exists():
        return "_No enrichment table._"
    e = pd.read_csv(p)
    e = e[(e["direction"] == direction) & (e["Adjusted P-value"] < 0.05)]
    e = e.sort_values("Adjusted P-value").drop_duplicates("Term").head(n)
    if e.empty:
        return "_No terms with FDR < 0.05._"
    return md(pd.DataFrame({
        "Library": e["library"].str.replace("_", " ").values,
        "Term": [clean_term(t) for t in e["Term"]],
        "Overlap": e["Overlap"].values,
        "FDR": [fmt_p(v) for v in e["Adjusted P-value"]],
        "Example genes": [", ".join(g.split(";")[:8]) for g in e["Genes"]],
    }))


def main() -> None:
    cohorts = pd.read_csv(T / "geo_cohort_summary.csv")
    demo = pd.read_csv(T / "sample_demographics.csv")
    qc = pd.read_csv(T / "qc_metrics.csv", index_col=0)
    de_sum = pd.read_csv(T / "DE_summary.csv")
    overlap = pd.read_csv(T / "DE_overlap.csv")
    age_sens = pd.read_csv(T / "DE_age_sensitivity_summary.csv").iloc[0]
    ifn = pd.read_csv(T / "interferon_score_tests.csv")
    enr_sum = pd.read_csv(T / "enrichment_summary.csv")
    ho = pd.read_csv(T / "classifier_holdout_metrics.csv")
    cv = pd.read_csv(T / "classifier_nested_cv_metrics.csv")
    perm = pd.read_csv(T / "classifier_permutation_test.csv").iloc[0]
    top_lr = pd.read_csv(T / "classifier_top_genes.csv")
    stable = pd.read_csv(T / "classifier_stable_genes.csv")
    rf = pd.read_csv(T / "classifier_rf_importance.csv")

    fh, fb, ib = (load_de(C.contrast_name(n, d)) for n, d in C.CONTRASTS)
    s_flu, s_bac, s_sh, n_sh_up, n_sh_dn = signatures(fh, fb, ib)

    excluded = qc[~qc["pass_qc"]]
    n_pass = int(qc["pass_qc"].sum())
    cvi = cv.set_index("model")
    hoi = ho.set_index("model")

    # ---------------- key numbers (machine-readable, used for README) ------
    key = {
        "samples_total_geo": int(cohorts["n_samples"].sum()),
        "samples_analysed": n_pass,
        "samples_excluded_qc": excluded.index.tolist(),
        "group_n": qc[qc["pass_qc"]]["group"].value_counts().to_dict(),
        "genes_tested": int(de_sum["genes_tested"].iloc[0]),
        "DEGs": {r["contrast"]: {"total": int(r["DEGs_total"]),
                                  "up": int(r.iloc[4]), "down": int(r.iloc[5])}
                 for _, r in de_sum.iterrows()},
        "shared_infection_DEGs_up": n_sh_up, "shared_infection_DEGs_down": n_sh_dn,
        "influenza_specific_up_genes": len(s_flu), "bacterial_specific_up_genes": len(s_bac),
        "age_sensitivity_pct_retained": float(age_sens["pct_main_DEGs_retained"]),
        "age_sensitivity_spearman_DEGs": float(age_sens["spearman_LFC_main_DEGs"]),
        "ifn_tests": ifn[["group_a", "group_b", "median_a", "median_b", "p_bonferroni"]].to_dict("records"),
        "holdout": ho[["model", "roc_auc", "accuracy", "n_correct", "accuracy_95ci_low_exact",
                       "accuracy_95ci_high_exact", "sensitivity_influenza", "specificity_bacterial",
                       "n_test"]].to_dict("records"),
        "nested_cv": cv[["model", "auc_mean_over_repeats", "auc_sd_over_repeats",
                         "balanced_accuracy_mean"]].to_dict("records"),
        "permutation": perm.to_dict(),
    }
    (T / "key_numbers.json").write_text(json.dumps(key, indent=2, default=float))

    # ---------------- markdown -------------------------------------------
    L = []
    a = L.append
    a("# Results report: host whole-blood response to influenza vs bacterial pneumonia\n")
    a(f"Dataset: **{C.GEO_ACCESSION}** ([GEO]({C.GEO_PAGE_URL})). "
      f"Generated automatically by `src/report.py` on {date.today().isoformat()}; every number "
      "below is read from `results/tables/`.\n")
    a("## Contents\n")
    sections = ["Cohort and QC", "Differential expression", "Top genes per contrast",
                "Gene signatures", "Pathway enrichment", "Interferon signature",
                "Classifier", "Classifier genes"]
    for i, s in enumerate(sections, 1):
        a(f"{i}. [{s}](#{i}-{s.lower().replace(' ', '-')})")
    if (T / "nasal_DE_summary.csv").exists():
        a("9. [Extension: infected nasal epithelium (GSE137747)]"
          "(#9-extension-infected-nasal-epithelium-gse137747)")
    a("")

    # 1
    a("## 1. Cohort and QC\n")
    a("Cohort labels exactly as they appear in the GEO metadata (`cohort` column):\n")
    a(md(cohorts.rename(columns={"cohort": "GEO cohort", "n_samples": "Samples", "n_subjects": "Subjects"})))
    a("\nGroups analysed here (before QC):\n")
    a(md(demo.rename(columns={"age_median": "Age median", "age_IQR": "Age IQR", "age_range": "Age range",
                              "female_n": "Female n", "female_pct": "Female %",
                              "batch1_n": "Batch 1", "batch2_n": "Batch 2"})))
    a(f"\n**Age is confounded with group**: the bacterial pneumonia cohort is much older than "
      f"the influenza and healthy cohorts. See the age sensitivity analysis (section 2) and "
      f"age-only classifier baseline (section 7).\n")
    exc = ", ".join(f"`{i}` ({r.group}, {r.library_size/1e6:.1f}M reads, {r.detected_genes:,} genes)"
                    for i, r in excluded.iterrows()) or "none"
    a(f"QC exclusions (< {C.QC_MIN_LIBRARY_SIZE/1e6:.0f}M reads or < {C.QC_MIN_DETECTED_GENES:,} "
      f"detected genes): {exc}. **{n_pass} samples** were analysed.\n")
    a(f"![QC metrics]({FIG}/qc/qc_sample_metrics.png)\n")
    a(f"![PCA]({FIG}/fig1_pca.png)\n")

    # 2
    a("## 2. Differential expression\n")
    a(f"PyDESeq2, design `~ batch + sex + group`; DEG = padj < {C.PADJ_THRESHOLD} and "
      f"|log2FC| > {C.LFC_THRESHOLD:g}. `up` = higher in the first-named group.\n")
    a(md(de_sum))
    a("\nOverlap of DEG sets:\n")
    a(md(overlap))
    a(f"\n**Age sensitivity (Influenza vs Bacterial re-fit with age as covariate):** "
      f"{int(age_sens['DEGs_age_adjusted']):,} DEGs (vs {int(age_sens['DEGs_main_model']):,} in the main model); "
      f"{int(age_sens['main_DEGs_still_padj_lt_0.05_same_sign']):,} "
      f"({age_sens['pct_main_DEGs_retained']:.1f}%) of the main DEGs remain significant with the same sign; "
      f"Spearman correlation of log2FC across main DEGs = {age_sens['spearman_LFC_main_DEGs']:.2f}.\n")
    a(f"![Volcano plots]({FIG}/fig2_volcano_all_contrasts.png)\n")

    # 3
    a("## 3. Top genes per contrast\n")
    a("Top 20 DEGs in each direction ranked by adjusted p-value (genes without an HGNC symbol "
      "omitted from these display tables; full tables in `results/tables/DE_*_full.csv`).\n")
    for (num, den), res in zip(C.CONTRASTS, (fh, fb, ib)):
        name = C.contrast_name(num, den)
        a(f"### {num} vs {den}\n")
        a(f"**Higher in {num}**\n")
        a(md(top_genes_table(res, up=True)))
        a(f"\n**Higher in {den}**\n")
        a(md(top_genes_table(res, up=False)))
        a(f"\n![Heatmap {name}]({FIG}/fig3_heatmap_top50_{name}.png)\n")

    # 4
    a("## 4. Gene signatures\n")
    a(f"**Influenza-specific** ({len(s_flu):,} genes): DEG *up* in Influenza vs Healthy **and** "
      "up in Influenza vs Bacterial. Top 25 by padj (Influenza vs Bacterial):\n")
    a(sig_md(s_flu, [("log2FC_FluVsHealthy", "log2FC vs Healthy"), ("padj_FluVsHealthy", "padj vs Healthy"),
                     ("log2FC_FluVsBact", "log2FC vs Bacterial"), ("padj_FluVsBact", "padj vs Bacterial")]))
    a(f"\n**Bacterial-specific** ({len(s_bac):,} genes): DEG *up* in Bacterial vs Healthy **and** "
      "up in Bacterial vs Influenza (negative log2FC in Influenza vs Bacterial). Top 25:\n")
    a(sig_md(s_bac, [("log2FC_BactVsHealthy", "log2FC vs Healthy"), ("padj_BactVsHealthy", "padj vs Healthy"),
                     ("log2FC_FluVsBact", "log2FC Flu vs Bact"), ("padj_FluVsBact", "padj Flu vs Bact")]))
    a(f"\n**Shared infection response** ({n_sh_up:,} up, {n_sh_dn:,} down): DEG in the same direction "
      "in both Influenza vs Healthy and Bacterial vs Healthy. Top 25 by the larger of the two padj:\n")
    a(sig_md(s_sh, [("log2FC_FluVsHealthy", "log2FC Flu vs Healthy"), ("padj_FluVsHealthy", "padj Flu"),
                    ("log2FC_BactVsHealthy", "log2FC Bact vs Healthy"), ("padj_BactVsHealthy", "padj Bact")]))
    a("")

    # 5
    a("## 5. Pathway enrichment\n")
    a("Over-representation (hypergeometric, gseapy) of up- and down-regulated DEGs separately, "
      "background = all tested genes with an HGNC symbol, gene sets with 10-500 genes, "
      "BH-adjusted within each library. Number of terms with FDR < 0.05:\n")
    piv = enr_sum.pivot_table(index=["contrast", "direction", "n_genes"], columns="library",
                              values="terms_FDR_lt_0.05").reset_index()
    a(md(piv))
    a("")
    for num, den in C.CONTRASTS:
        name = C.contrast_name(num, den)
        a(f"### {num} vs {den}\n")
        a(f"**Higher in {num}**\n")
        a(enrichment_md(name, f"up_in_{num}"))
        a(f"\n**Higher in {den}**\n")
        a(enrichment_md(name, f"up_in_{den}"))
        a(f"\n![Enrichment {name}]({FIG}/fig4_enrichment_{name}.png)\n")

    # 6
    a("## 6. Interferon signature\n")
    term = clean_term(ifn["gene_set"].iloc[0])
    a(f"Per-sample score = mean z-scored VST expression of the {int(ifn['n_genes'].iloc[0])} expressed "
      f"genes in Reactome *{term}*. Mann-Whitney U, Bonferroni-adjusted over 3 comparisons.\n")
    t = ifn[["group_a", "group_b", "median_a", "median_b", "p_value", "p_bonferroni"]].copy()
    t[["median_a", "median_b"]] = t[["median_a", "median_b"]].round(3)
    t["p_value"] = t["p_value"].map(fmt_p)
    t["p_bonferroni"] = t["p_bonferroni"].map(fmt_p)
    a(md(t))
    a(f"\n![IFN score]({FIG}/fig7_interferon_score.png)\n")

    # 7
    a("## 7. Classifier\n")
    a("Task: Influenza (positive class) vs bacterial pneumonia. All feature processing (log-CPM, expression filter, univariate selection, scaling) is "
      "inside the cross-validated pipeline, so test samples never inform feature selection.\n")
    a(f"**Hold-out test set** (stratified {int(100*(1-C.TEST_SIZE))}/{int(100*C.TEST_SIZE)} split, "
      "scored once):\n")
    h = ho[["model", "roc_auc", "accuracy", "accuracy_95ci_low_exact", "accuracy_95ci_high_exact",
            "sensitivity_influenza", "specificity_bacterial", "TP", "FN", "TN", "FP", "n_train",
            "n_test", "best_params"]].copy()
    for c in ["roc_auc", "accuracy", "accuracy_95ci_low_exact", "accuracy_95ci_high_exact",
              "sensitivity_influenza", "specificity_bacterial"]:
        h[c] = h[c].round(3)
    h = h.rename(columns={"accuracy_95ci_low_exact": "acc 95% CI low (exact)",
                          "accuracy_95ci_high_exact": "acc 95% CI high (exact)"})
    a(md(h))
    a("\nWith only "
      f"{int(ho['n_test'].iloc[0])} test samples the hold-out estimate is very uncertain (a bootstrap "
      "AUC interval is degenerate under perfect separation, so the exact binomial CI on accuracy is "
      "shown instead). The nested CV below is the more reliable estimate.\n")
    a(f"\n**Nested repeated cross-validation** (outer {C.OUTER_FOLDS}-fold x {C.OUTER_REPEATS} "
      f"repeats, inner {C.INNER_FOLDS}-fold grid search), with non-transcriptomic baselines:\n")
    c2 = cv[["model", "auc_mean_over_repeats", "auc_sd_over_repeats", "balanced_accuracy_mean",
             "sensitivity_mean", "specificity_mean"]].copy()
    c2.iloc[:, 1:] = c2.iloc[:, 1:].astype(float).round(3)
    a(md(c2))
    a(f"\n**Permutation test** (logistic regression, k = 50, C = 1, 5-fold CV): observed AUC "
      f"{perm['observed_cv_auc']:.3f}; null mean {perm['perm_auc_mean']:.3f} (95th pct "
      f"{perm['perm_auc_95pct']:.3f}); p = {perm['p_value']:.4f} "
      f"({int(perm['n_permutations'])} permutations; minimum attainable p = "
      f"{1/(perm['n_permutations']+1):.4f}).\n")
    a(f"![ROC]({FIG}/fig5_classifier_roc.png)\n")
    a(f"![Confusion]({FIG}/fig6_confusion_matrices.png)\n")

    # 8
    a("## 8. Classifier genes\n")
    a("**Most stably selected genes** - fraction of the "
      f"{C.OUTER_FOLDS*C.OUTER_REPEATS} outer-fold logistic-regression fits in which the gene was "
      "selected (independent of any single refit). DE columns from the Influenza vs Bacterial contrast:\n")
    st = stable.head(25).copy()
    a(md(pd.DataFrame({
        "Gene": st["symbol"], "Selected in % of folds": (100 * st["selection_freq_nested_cv"]).round(0).astype(int),
        "DE log2FC (Flu/Bact)": st["DE_log2FoldChange"].round(2),
        "DE padj": st["DE_padj"].map(fmt_p),
        "Higher in": np.where(st["DE_log2FoldChange"] > 0, "Influenza", "Bacterial")})))
    a(f"\n**Final logistic-regression model refit on all samples** ({len(top_lr)} genes; standardised "
      "coefficients, positive = pushes towards Influenza). `age rho` = Spearman correlation with age "
      "*within the bacterial group* (ages 33-87) - a check on whether a gene tracks age rather than "
      "infection type:\n")
    tl = top_lr.head(30).copy()
    a(md(pd.DataFrame({
        "Gene": tl["symbol"], "Coefficient": tl["lr_coefficient"].round(3), "Higher in": tl["higher_in"],
        "Selected in % of folds": (100 * tl["selection_freq_nested_cv"]).round(0).astype(int),
        "DE log2FC": tl["DE_log2FoldChange"].round(2), "DE padj": tl["DE_padj"].map(fmt_p),
        "age rho (bacterial)": tl["age_rho_within_bacterial"].round(2),
        "age p": tl["age_p_within_bacterial"].map(fmt_p)})))
    n_age = int((top_lr["age_p_within_bacterial"] < 0.05).sum())
    a(f"\n{n_age} of {len(top_lr)} final-model genes have a nominal (uncorrected) age association "
      "(p < 0.05) within the bacterial group.\n")
    a("**Random forest - top 15 genes by impurity importance** (final model refit on all samples):\n")
    a(md(rf.head(15).assign(rf_importance=lambda d: d["rf_importance"].round(4))[["symbol", "gene_id", "rf_importance"]]))
    a(f"\n![Classifier genes]({FIG}/fig8_classifier_genes.png)\n")

    # 9 (optional)
    if (T / "nasal_DE_summary.csv").exists():
        nsum = pd.read_csv(T / "nasal_DE_summary.csv")
        nov = pd.read_csv(T / "nasal_blood_overlap.csv")
        nifn = pd.read_csv(T / "nasal_ifn_score_tests.csv")
        nmeta = pd.read_csv(T / "nasal_sample_metadata.csv")
        a("## 9. Extension: infected nasal epithelium (GSE137747)\n")
        a("In-vitro differentiated nasal epithelial cells from "
          f"{nmeta['donor'].nunique()} donors, 0 h (uninfected) and 8 / 24 / 48 h after influenza "
          "infection ([GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137747)). "
          "PyDESeq2 `~ donor + time` (paired). "
          f"{int(nmeta['label_conflict'].sum())} samples whose GEO title and characteristics give "
          "different time points were excluded: "
          + ", ".join(f"`{t}`" for t in nmeta.loc[nmeta['label_conflict'], 'title']) + ".\n")
        a(md(nsum))
        a("\n**Overlap with the blood influenza signature** (genes up in Influenza vs Healthy blood; "
          "hypergeometric test over genes tested in both datasets; Spearman correlation of log2FC):\n")
        o = nov.drop(columns="overlap_genes_top").copy()
        o["hypergeom_p"] = o["hypergeom_p"].map(fmt_p)
        a(md(o))
        best = nov.loc[nov["overlap_up"].idxmax()]
        a(f"\nShared up-regulated genes at {best['nasal_contrast']} (first 40 by nasal padj): "
          f"{', '.join(str(best['overlap_genes_top']).split(';'))}\n")
        a("**Nasal IFN-α/β score vs 0 h** (paired Wilcoxon signed-rank; with 7 donors the "
          "smallest attainable p is 0.0156):\n")
        ni = nifn.copy()
        ni[["median_0h", "median_t"]] = ni[["median_0h", "median_t"]].round(3)
        ni["wilcoxon_p"] = ni["wilcoxon_p"].map(fmt_p)
        a(md(ni))
        if (T / "nasal_enrichment_up.csv").exists():
            ne = pd.read_csv(T / "nasal_enrichment_up.csv")
            ne = ne.sort_values("Adjusted P-value").groupby("contrast", sort=False).head(5)
            ne = ne.assign(Term=ne["Term"].map(clean_term), FDR=ne["Adjusted P-value"].map(fmt_p))
            a("\n**Top enriched terms among nasal up-regulated genes:**\n")
            a(md(ne[["contrast", "library", "Term", "Overlap", "FDR"]]))
        a(f"\n![Nasal IFN]({FIG}/fig9_nasal_ifn_timecourse.png)\n")
        a(f"![Blood vs nasal]({FIG}/fig10_blood_vs_nasal_lfc.png)\n")
        key["nasal"] = {"DE": nsum.to_dict("records"),
                        "overlap": nov.drop(columns="overlap_genes_top").to_dict("records"),
                        "ifn_tests": nifn.to_dict("records")}
        (T / "key_numbers.json").write_text(json.dumps(key, indent=2, default=float))

    a("---\n*Self-initiated learning project. Single cohort, not externally validated; the classifier "
      "is a demonstration, not a clinical tool.*\n")

    (C.RESULTS_DIR / "REPORT.md").write_text("\n".join(L), encoding="utf-8")
    print(f"Wrote {C.RESULTS_DIR / 'REPORT.md'} and {T / 'key_numbers.json'}")
    print(f"Influenza-specific genes: {len(s_flu)}, bacterial-specific: {len(s_bac)}, "
          f"shared up/down: {n_sh_up}/{n_sh_dn}")


if __name__ == "__main__":
    main()
