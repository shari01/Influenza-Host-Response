"""Step 6 - Publication-quality figures (PNG 300 dpi + PDF) in results/figures/.

  fig1_pca                       PCA of VST expression coloured by group
  fig2_volcano_<contrast>        volcano plot per contrast (+ combined panel)
  fig3_heatmap_<contrast>        top-50 DEGs, z-scored VST, sample annotation bar
  fig4_enrichment_<contrast>     ORA dotplot (KEGG / Reactome / GO BP), up & down
  fig5_classifier_roc            nested-CV ROC, hold-out ROC, permutation null
  fig6_confusion_matrices        hold-out and nested-CV confusion matrices
  fig7_interferon_score          type-I IFN score per group
  fig8_classifier_genes          expression of the most stable classifier genes

Run:  python src/figures.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402
import common  # noqa: E402
import plotting as P  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402
from adjustText import adjust_text  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402

MODEL_COLORS = {"Logistic regression": C.INK, "Random forest": "#6a4ce2",
                "Age only (baseline)": "#a8a8a8", "Age + sex (baseline)": "#a8a8a8"}
BATCH_COLORS = {"1": "#6a4ce2", "2": "#f2a600"}
SEX_COLORS = {"Female": "#ee7fac", "Male": "#008a17"}
PRETTY = {f"{n}_vs_{d}": f"{n} vs {d}" for n, d in C.CONTRASTS}


def load_vst():
    vst = pd.read_csv(C.PROCESSED_DIR / "vst_qcpass.csv.gz", index_col=0)
    _, meta, ann = common.load_processed(qc_pass_only=True)
    return vst[meta.index], meta, ann


# ---------------------------------------------------------------------------
def fig_pca(vst, meta):
    top = vst.var(axis=1).sort_values(ascending=False).index[:C.N_TOP_VAR_GENES_PCA]
    X = vst.loc[top].T
    pca = PCA(n_components=2, random_state=C.RANDOM_STATE)
    pcs = pca.fit_transform(X - X.mean(axis=0))
    ve = pca.explained_variance_ratio_ * 100
    fig, ax = plt.subplots(figsize=(4.8, 4.0))
    for g in C.GROUP_ORDER:
        m = (meta["group"] == g).values
        ax.scatter(pcs[m, 0], pcs[m, 1], s=34, color=C.GROUP_COLORS[g], edgecolor="white",
                   linewidth=0.8, label=f"{g} (n={m.sum()})", zorder=3)
        cx, cy = np.median(pcs[m, 0]), np.median(pcs[m, 1])
        ax.annotate(g, (cx, cy), xytext=(0, 0), textcoords="offset points", fontsize=9,
                    fontweight="bold", color=C.INK, ha="center", va="center", zorder=4,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.75))
    ax.set_xlabel(f"PC1 ({ve[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({ve[1]:.1f}% variance)")
    ax.set_title(f"Whole-blood transcriptome PCA\n(VST, top {C.N_TOP_VAR_GENES_PCA} variable genes)",
                 loc="left")
    ax.legend(loc="upper right", handletextpad=0.2, borderaxespad=0.2)
    ax.grid(True)
    ax.set_axisbelow(True)
    P.save(fig, "fig1_pca")
    pd.DataFrame({"PC": ["PC1", "PC2"], "variance_explained_pct": ve.round(2)}).to_csv(
        C.TABLES_DIR / "pca_variance_explained.csv", index=False)
    return ve


# ---------------------------------------------------------------------------
def volcano_ax(ax, res, num, den, n_label=10):
    d = res.dropna(subset=["padj"]).copy()
    floor = d.loc[d["padj"] > 0, "padj"].min()
    d["nlp"] = -np.log10(d["padj"].clip(lower=floor))
    up = d["is_DEG"] & (d["log2FoldChange"] > 0)
    dn = d["is_DEG"] & (d["log2FoldChange"] < 0)
    ns = ~(up | dn)
    ax.scatter(d.loc[ns, "log2FoldChange"], d.loc[ns, "nlp"], s=4, color=C.NS_COLOR,
               alpha=0.5, linewidth=0, rasterized=True)
    ax.scatter(d.loc[up, "log2FoldChange"], d.loc[up, "nlp"], s=6, color=C.UP_COLOR,
               alpha=0.8, linewidth=0, rasterized=True)
    ax.scatter(d.loc[dn, "log2FoldChange"], d.loc[dn, "nlp"], s=6, color=C.DOWN_COLOR,
               alpha=0.8, linewidth=0, rasterized=True)
    for x in (-C.LFC_THRESHOLD, C.LFC_THRESHOLD):
        ax.axvline(x, color=C.AXIS, linewidth=0.7, zorder=0)
    ax.axhline(-np.log10(C.PADJ_THRESHOLD), color=C.AXIS, linewidth=0.7, zorder=0)
    lab = pd.concat([d[up].nsmallest(n_label, "padj"), d[dn].nsmallest(n_label, "padj")])
    texts = [ax.text(r.log2FoldChange, r.nlp, r.symbol, fontsize=6.5, color=C.INK)
             for r in lab.itertuples()]
    adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color=C.INK_SECONDARY, lw=0.4),
                expand=(1.2, 1.4))
    # x-limits cover every DEG so no significant gene is clipped
    lim = max(d.loc[d["is_DEG"], "log2FoldChange"].abs().max(),
              np.nanpercentile(d["log2FoldChange"].abs(), 99.95)) * 1.05
    ax.set_xlim(-lim, lim)
    ax.set_ylim(0, d["nlp"].max() * 1.08)
    ax.set_xlabel(f"log2 fold change ({num} / {den})")
    ax.set_ylabel("-log10 adjusted p-value")
    ax.set_title(f"{num} vs {den}", loc="left", pad=22)
    ax.text(0.98, 0.02, f"{up.sum():,} higher in {num}", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=7.5, color=C.INK)
    ax.text(0.02, 0.02, f"{dn.sum():,} higher in {den}", transform=ax.transAxes, ha="left",
            va="bottom", fontsize=7.5, color=C.INK)
    # Colour key (identity is never colour-alone: the counts above name the sides)
    ax.scatter([], [], s=12, color=C.UP_COLOR, label=f"Higher in {num}")
    ax.scatter([], [], s=12, color=C.DOWN_COLOR, label=f"Higher in {den}")
    ax.scatter([], [], s=12, color=C.NS_COLOR, label="Not DEG")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=7,
              handletextpad=0.1, borderaxespad=0.1, columnspacing=0.8)


def fig_volcanoes():
    fig_all, axes = plt.subplots(1, 3, figsize=(14, 4.6))
    for ax_all, (num, den) in zip(axes, C.CONTRASTS):
        name = C.contrast_name(num, den)
        res = pd.read_csv(C.TABLES_DIR / f"DE_{name}_full.csv", index_col=0)
        fig, ax = plt.subplots(figsize=(5.2, 4.6))
        volcano_ax(ax, res, num, den)
        ax.set_title(f"{num} vs {den}  (padj < {C.PADJ_THRESHOLD}, |log2FC| > {C.LFC_THRESHOLD:g})",
                     loc="left", pad=22)
        P.save(fig, f"fig2_volcano_{name}")
        volcano_ax(ax_all, res, num, den, n_label=8)
    fig_all.tight_layout()
    P.save(fig_all, "fig2_volcano_all_contrasts")


# ---------------------------------------------------------------------------
def fig_heatmaps(vst, meta, ann):
    order = meta.sort_values(["group"]).index
    col_ann = pd.DataFrame({
        "Group": meta.loc[order, "group"].astype(str).map(C.GROUP_COLORS),
        "Batch": meta.loc[order, "batch"].map(BATCH_COLORS),
        "Sex": meta.loc[order, "sex"].map(SEX_COLORS),
    }, index=order)
    for num, den in C.CONTRASTS:
        name = C.contrast_name(num, den)
        degs = pd.read_csv(C.TABLES_DIR / f"DE_{name}_DEGs.csv", index_col=0)
        degs = degs[degs.index.isin(ann.index[ann["has_symbol"]])]
        top = degs.nsmallest(50, "padj")
        z = vst.loc[top.index, order]
        z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0).clip(-2.5, 2.5)
        z.index = top["symbol"].values
        # within-group column clustering for readability
        cols = []
        for g in C.GROUP_ORDER:
            s = order[meta.loc[order, "group"] == g]
            if len(s) > 2:
                link = sns.clustermap(z[s], row_cluster=False, col_cluster=True,
                                      method="average", metric="correlation")
                cols += list(z[s].columns[link.dendrogram_col.reordered_ind])
                plt.close(link.figure)
            else:
                cols += list(s)
        g = sns.clustermap(z[cols], cmap=P.diverging_cmap(), center=0, vmin=-2.5, vmax=2.5,
                           col_cluster=False, row_cluster=True, method="average",
                           metric="correlation", col_colors=col_ann.loc[cols],
                           xticklabels=False, yticklabels=True, figsize=(8.2, 9.4),
                           dendrogram_ratio=(0.08, 0.04), colors_ratio=0.018,
                           cbar_pos=(0.02, 0.86, 0.018, 0.07))
        g.ax_cbar.set_title("Row z-score\n(VST)", fontsize=7, loc="left")
        g.ax_cbar.tick_params(labelsize=6.5)
        g.ax_heatmap.tick_params(axis="y", labelsize=6.5, length=0)
        g.ax_heatmap.set_xlabel(f"Samples (n={len(cols)}), ordered by group")
        g.ax_heatmap.set_ylabel("")
        # group boundaries
        pos = 0
        for gname in C.GROUP_ORDER:
            n = int((meta["group"] == gname).sum())
            if pos:
                g.ax_heatmap.axvline(pos, color="white", linewidth=1.5)
            g.ax_heatmap.text(pos + n / 2, -2.2, gname, ha="center", va="bottom", fontsize=8,
                              fontweight="bold", transform=g.ax_heatmap.transData, clip_on=False)
            pos += n
        handles = [Patch(color=c, label=l) for l, c in C.GROUP_COLORS.items()]
        handles += [Patch(color=c, label=f"Batch {l}") for l, c in BATCH_COLORS.items()]
        handles += [Patch(color=c, label=l) for l, c in SEX_COLORS.items()]
        g.ax_heatmap.legend(handles=handles, ncol=7, loc="upper center",
                            bbox_to_anchor=(0.5, -0.03), fontsize=7, frameon=False,
                            handlelength=1, columnspacing=0.8)
        g.figure.suptitle(f"Top 50 DEGs (by adjusted p): {num} vs {den}", x=0.55, y=1.0,
                          fontweight="bold", fontsize=10)
        P.save(g.figure, f"fig3_heatmap_top50_{name}")


# ---------------------------------------------------------------------------
def clean_term(t: str, lib: str) -> str:
    t = re.sub(r"\s*R-HSA-\d+$", "", t)
    t = re.sub(r"\s*\(GO:\d+\)$", "", t)
    tag = {"KEGG": "KEGG", "Reactome": "Reactome", "GO_BP": "GO BP"}[lib]
    t = t if len(t) <= 58 else t[:56] + "..."
    return f"{t}  [{tag}]"


def fig_enrichment(n_per_dir=10):
    for num, den in C.CONTRASTS:
        name = C.contrast_name(num, den)
        path = C.TABLES_DIR / f"enrichment_{name}.csv"
        if not path.exists():
            continue
        tab = pd.read_csv(path)
        tab = tab[tab["Adjusted P-value"] < 0.05]
        dirs = [f"up_in_{num}", f"up_in_{den}"]
        panels = []
        for d in dirs:
            sub = tab[tab["direction"] == d].copy()
            # de-duplicate near-identical term names across libraries
            sub["label"] = [clean_term(t, l) for t, l in zip(sub["Term"], sub["library"])]
            sub = sub.sort_values("Adjusted P-value").drop_duplicates("Term").head(n_per_dir)
            panels.append(sub.iloc[::-1])
        if all(p.empty for p in panels):
            continue
        allv = pd.concat(panels)
        nlp = -np.log10(allv["Adjusted P-value"])
        vmin, vmax = nlp.min(), nlp.max()
        smax = allv["n_overlap"].max()
        heights = [max(len(p), 1) for p in panels]
        fig, axes = plt.subplots(2, 1, figsize=(7.6, 0.27 * sum(heights) + 2.0),
                                 gridspec_kw={"height_ratios": heights})
        sc = None
        for ax, sub, d in zip(axes, panels, dirs):
            other = num if d == f"up_in_{num}" else den
            title = f"Higher in {other}"
            if sub.empty:
                ax.text(0.5, 0.5, "No terms with FDR < 0.05", ha="center", va="center",
                        transform=ax.transAxes, color=C.INK_SECONDARY)
                ax.set_axis_off()
                ax.set_title(title, loc="left")
                continue
            sc = ax.scatter(sub["gene_ratio"], range(len(sub)),
                            s=20 + 180 * sub["n_overlap"] / smax,
                            c=-np.log10(sub["Adjusted P-value"]), cmap=P.sequential_cmap(),
                            vmin=vmin, vmax=vmax, edgecolor="white", linewidth=0.6, zorder=3)
            ax.set_yticks(range(len(sub)), sub["label"], fontsize=7.5)
            ax.set_ylim(-0.7, len(sub) - 0.3)
            ax.set_xlim(0, allv["gene_ratio"].max() * 1.15)
            ax.xaxis.grid(True)
            ax.set_axisbelow(True)
            ax.set_title(f"{title} (top {len(sub)} terms by FDR)", loc="left")
            ax.set_xlabel("Gene ratio (overlap / DEGs in list)")
        fig.suptitle(f"Pathway over-representation: {num} vs {den}", x=0.01, ha="left",
                     fontweight="bold")
        fig.tight_layout(rect=(0, 0, 0.92, 1))
        if sc is not None:
            cax = fig.add_axes([0.93, 0.55, 0.018, 0.25])
            cb = fig.colorbar(sc, cax=cax)
            cb.set_label("-log10 FDR", fontsize=7.5)
            for n in sorted({int(round(smax * f)) for f in (0.25, 0.5, 1.0)} - {0}):
                axes[0].scatter([], [], s=20 + 180 * n / smax, color=C.SEQ_BLUE[3], label=str(n))
            axes[0].legend(title="Genes", loc="upper left", bbox_to_anchor=(1.01, 0.45 if heights[0] > 4 else 1.0),
                           fontsize=7, title_fontsize=7.5, labelspacing=1.0)
        P.save(fig, f"fig4_enrichment_{name}")


# ---------------------------------------------------------------------------
def fig_roc():
    with open(C.TABLES_DIR / "classifier_roc_curves.json") as fh:
        rc = json.load(fh)
    cv = pd.read_csv(C.TABLES_DIR / "classifier_nested_cv_metrics.csv").set_index("model")
    ho = pd.read_csv(C.TABLES_DIR / "classifier_holdout_metrics.csv").set_index("model")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))

    ax = axes[0]
    for name in ["Logistic regression", "Random forest", "Age only (baseline)"]:
        c = rc["nested_cv"][name]
        fpr, m, s = map(np.array, (c["fpr"], c["tpr_mean"], c["tpr_sd"]))
        auc, sd = cv.loc[name, "auc_mean_over_repeats"], cv.loc[name, "auc_sd_over_repeats"]
        ls = "-" if "baseline" not in name else (0, (1, 0))
        ax.plot(fpr, m, color=MODEL_COLORS[name], linewidth=2, linestyle=ls,
                label=f"{name}: AUC {auc:.2f} ± {sd:.2f}")
        if "baseline" not in name:
            ax.fill_between(fpr, np.clip(m - s, 0, 1), np.clip(m + s, 0, 1),
                            color=MODEL_COLORS[name], alpha=0.12, linewidth=0)
    ax.plot([0, 1], [0, 1], color=C.AXIS, linewidth=0.8)
    ax.set_title(f"A  Nested CV ({C.OUTER_FOLDS}-fold x {C.OUTER_REPEATS} repeats)\nmean ROC ± SD across outer folds",
                 loc="left")

    ax = axes[1]
    for name in ["Logistic regression", "Random forest"]:
        c = rc["holdout"][name]
        r = ho.loc[name]
        lw, ls = (3.2, "-") if name == "Logistic regression" else (1.6, (0, (4, 2)))
        ax.step(c["fpr"], c["tpr"], where="post", color=MODEL_COLORS[name], linewidth=lw,
                linestyle=ls,
                label=(f"{name}: AUC {r['roc_auc']:.2f}; {int(r['n_correct'])}/{int(r['n_test'])} correct "
                       f"(acc. 95% CI {100*r['accuracy_95ci_low_exact']:.0f}-"
                       f"{100*r['accuracy_95ci_high_exact']:.0f}%)"))
    ax.plot([0, 1], [0, 1], color=C.AXIS, linewidth=0.8)
    n_te = int(ho.iloc[0]["n_test"])
    ax.set_title(f"B  Held-out test set (n={n_te}, scored once)\nexact Clopper-Pearson CI on accuracy",
                 loc="left")

    for ax in axes[:2]:
        ax.set_xlabel("False positive rate (1 - specificity)")
        ax.set_ylabel("True positive rate (sensitivity, Influenza)")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.set_aspect("equal")
        ax.legend(loc="lower right", fontsize=7)
        ax.grid(True)
        ax.set_axisbelow(True)

    ax = axes[2]
    null = np.array(rc["permutation"]["null"])
    obs = rc["permutation"]["observed"]
    ax.hist(null, bins=25, color=C.NS_COLOR, edgecolor="white", linewidth=0.8)
    ax.axvline(obs, color=C.INK, linewidth=2)
    p = pd.read_csv(C.TABLES_DIR / "classifier_permutation_test.csv").iloc[0]
    ax.text(obs, ax.get_ylim()[1] * 0.95, f" observed\n AUC {obs:.2f}\n p = {p['p_value']:.3f}",
            ha="right" if obs > 0.8 else "left", va="top", fontsize=7.5)
    ax.set_xlabel("Cross-validated ROC-AUC")
    ax.set_ylabel("Permutations")
    ax.set_title(f"C  Label-permutation null ({len(null)} permutations)", loc="left")
    fig.suptitle("Influenza vs bacterial pneumonia classifier (whole-blood RNA-seq)",
                 x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    P.save(fig, "fig5_classifier_roc")


def fig_confusion():
    ho = pd.read_csv(C.TABLES_DIR / "classifier_holdout_metrics.csv").set_index("model")
    cv = pd.read_csv(C.TABLES_DIR / "classifier_nested_cv_metrics.csv").set_index("model")
    labels = ["Bacterial", "Influenza"]
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.3))
    panels = []
    for name in ["Logistic regression", "Random forest"]:
        r = ho.loc[name]
        panels.append((f"{name}\nheld-out test", np.array([[r.TN, r.FP], [r.FN, r.TP]]), "{:.0f}"))
    for name in ["Logistic regression", "Random forest"]:
        r = cv.loc[name]
        panels.append((f"{name}\nnested CV (mean per repeat)",
                       np.array([[r.TN_mean, r.FP_mean], [r.FN_mean, r.TP_mean]]), "{:.1f}"))
    for ax, (title, m, fmt) in zip(axes, panels):
        frac = m / m.sum(axis=1, keepdims=True)
        ax.imshow(frac, cmap=P.sequential_cmap(), vmin=0, vmax=1)
        for i in range(2):
            for j in range(2):
                ax.text(j, i, fmt.format(m[i, j]) + f"\n({100*frac[i, j]:.0f}%)", ha="center",
                        va="center", fontsize=9, color="white" if frac[i, j] > 0.6 else C.INK)
        ax.set_xticks([0, 1], labels)
        ax.set_yticks([0, 1], labels)
        ax.set_xlabel("Predicted")
        ax.set_ylabel("True")
        ax.set_title(title, loc="left", fontsize=9)
        for s in ax.spines.values():
            s.set_visible(False)
    fig.suptitle("Confusion matrices (threshold 0.5; % of true class)", x=0.01, ha="left",
                 fontweight="bold")
    fig.tight_layout()
    P.save(fig, "fig6_confusion_matrices")


# ---------------------------------------------------------------------------
def strip_box(ax, df, value, ylabel):
    rng = np.random.default_rng(1)
    data = [df.loc[df["group"] == g, value].values for g in C.GROUP_ORDER]
    bp = ax.boxplot(data, positions=range(3), widths=0.5, showfliers=False, patch_artist=True,
                    medianprops=dict(color=C.INK, linewidth=1.4),
                    boxprops=dict(facecolor="white", edgecolor=C.AXIS),
                    whiskerprops=dict(color=C.AXIS), capprops=dict(color=C.AXIS))
    for i, (g, v) in enumerate(zip(C.GROUP_ORDER, data)):
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=16, color=C.GROUP_COLORS[g],
                   edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_xticks(range(3), C.GROUP_ORDER)
    ax.set_ylabel(ylabel)
    ax.yaxis.grid(True)
    ax.set_axisbelow(True)
    return bp


def fig_interferon():
    s = pd.read_csv(C.TABLES_DIR / "interferon_score.csv", index_col=0)
    t = pd.read_csv(C.TABLES_DIR / "interferon_score_tests.csv")
    fig, ax = plt.subplots(figsize=(4.2, 3.8))
    strip_box(ax, s, "ifn_score", "Type-I IFN score\n(mean z-scored VST)")
    ymax = s["ifn_score"].max()
    pos = {g: i for i, g in enumerate(C.GROUP_ORDER)}
    step = (s["ifn_score"].max() - s["ifn_score"].min()) * 0.1
    for k, r in enumerate(t.itertuples()):
        a, b = pos[r.group_a], pos[r.group_b]
        y = ymax + step * (k + 0.6)
        ax.plot([a, a, b, b], [y - step * 0.2, y, y, y - step * 0.2], color=C.INK, linewidth=0.8)
        ptxt = f"p = {r.p_bonferroni:.1e}" if r.p_bonferroni < 0.001 else f"p = {r.p_bonferroni:.3f}"
        ax.text((a + b) / 2, y, ptxt, ha="center", va="bottom", fontsize=7)
    term = re.sub(r"\s*R-HSA-\d+$", "", t["gene_set"].iloc[0])
    ax.set_title(f"Type-I interferon signature\n({term}, {int(t['n_genes'].iloc[0])} genes)",
                 loc="left", fontsize=9)
    ax.text(0, -0.2, "Mann-Whitney U, Bonferroni-adjusted", transform=ax.transAxes,
            fontsize=7, color=C.INK_SECONDARY)
    P.save(fig, "fig7_interferon_score")


def fig_classifier_genes(vst, meta, n=8):
    stable = pd.read_csv(C.TABLES_DIR / "classifier_stable_genes.csv", index_col=0)
    stable = stable[stable.index.isin(vst.index)].head(n)
    ncol = 4
    fig, axes = plt.subplots(int(np.ceil(len(stable) / ncol)), ncol, figsize=(11, 5.2))
    for ax, (gid, r) in zip(axes.ravel(), stable.iterrows()):
        df = pd.DataFrame({"v": vst.loc[gid, meta.index].values, "group": meta["group"].astype(str).values})
        strip_box(ax, df, "v", "VST expression")
        side = "Influenza" if r["DE_log2FoldChange"] > 0 else "Bacterial"
        ax.set_title(f"{r['symbol']}", loc="left", fontsize=10)
        ax.text(0.02, 0.98, f"selected in {100*r['selection_freq_nested_cv']:.0f}% of folds\n"
                f"higher in {side} (log2FC {r['DE_log2FoldChange']:+.1f})",
                transform=ax.transAxes, va="top", fontsize=6.5, color=C.INK_SECONDARY)
        ax.tick_params(axis="x", labelsize=7)
    for ax in axes.ravel()[len(stable):]:
        ax.set_axis_off()
    fig.suptitle("Most stably selected classifier genes (logistic regression, nested CV)",
                 x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    P.save(fig, "fig8_classifier_genes")


def main() -> None:
    P.set_style()
    vst, meta, ann = load_vst()
    print("Figures:")
    fig_pca(vst, meta)
    fig_volcanoes()
    fig_heatmaps(vst, meta, ann)
    fig_enrichment()
    fig_interferon()
    if (C.TABLES_DIR / "classifier_roc_curves.json").exists():
        fig_roc()
        fig_confusion()
        fig_classifier_genes(vst, meta)
    else:
        print("  classifier outputs missing - run classifier.py first")


if __name__ == "__main__":
    main()
