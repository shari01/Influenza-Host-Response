"""Step 2 - Sample-level quality control.

Computes per-sample metrics (library size, detected genes, % globin reads,
% mitochondrial reads). Samples below absolute floors (QC_MIN_LIBRARY_SIZE
reads or QC_MIN_DETECTED_GENES detected genes) are excluded; robust MAD
outlier flags are also reported but are informational only (rationale in
config.py and docs/methods.md). Draws QC plots: metric strip plots, PCA
(coloured by group, batch and sex) and a clustered sample-sample correlation
heatmap.

Outputs
  results/tables/qc_metrics.csv
  results/tables/qc_pca_coordinates.csv
  results/figures/qc/*.png|pdf
  data/processed/samples_pass_qc.txt   (used by every downstream step)

Run:  python src/qc.py
"""
from __future__ import annotations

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
from sklearn.decomposition import PCA  # noqa: E402

GLOBIN_GENES = ["HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ", "HBE1"]
BATCH_COLORS = {"1": "#6a4ce2", "2": "#f2a600"}
SEX_COLORS = {"Female": "#ee7fac", "Male": "#008a17", "Unknown": "#c2c2c2"}


def mad_low_flag(x: pd.Series, k: float) -> pd.Series:
    med = x.median()
    mad = 1.4826 * (x - med).abs().median()
    return x < (med - k * mad)


def compute_metrics(counts: pd.DataFrame, meta: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    sym = ann["label"].reindex(counts.index)
    lib = counts.sum(axis=0)
    qc = pd.DataFrame({
        "group": meta["group"].astype(str),
        "batch": meta["batch"],
        "sex": meta["sex"],
        "library_size": lib,
        "detected_genes": (counts > 0).sum(axis=0),
        "pct_globin": 100 * counts[sym.isin(GLOBIN_GENES).values].sum(axis=0) / lib,
        "pct_mito": 100 * counts[sym.str.startswith("MT-").fillna(False).values].sum(axis=0) / lib,
    })
    # Informational robust-outlier flags (not used for exclusion)
    qc["mad_flag_libsize"] = mad_low_flag(np.log10(qc["library_size"]), C.QC_MAD_CUTOFF)
    qc["mad_flag_detected"] = mad_low_flag(qc["detected_genes"].astype(float), C.QC_MAD_CUTOFF)
    # Exclusion rule: absolute floors
    qc["fail_libsize"] = qc["library_size"] < C.QC_MIN_LIBRARY_SIZE
    qc["fail_detected"] = qc["detected_genes"] < C.QC_MIN_DETECTED_GENES
    qc["pass_qc"] = ~(qc["fail_libsize"] | qc["fail_detected"])
    return qc


def plot_metrics(qc: pd.DataFrame) -> None:
    metrics = [("library_size", "Library size (million reads)", 1e-6),
               ("detected_genes", "Detected genes (count > 0)", 1e-3),
               ("pct_globin", "Globin reads (%)", 1),
               ("pct_mito", "Mitochondrial reads (%)", 1)]
    fig, axes = plt.subplots(1, 4, figsize=(11, 3.2))
    rng = np.random.default_rng(0)
    for ax, (col, label, scale) in zip(axes, metrics):
        for i, g in enumerate(C.GROUP_ORDER):
            d = qc[qc["group"] == g]
            y = d[col] * scale
            x = i + rng.uniform(-0.18, 0.18, len(d))
            ax.scatter(x[d["pass_qc"]], y[d["pass_qc"]], s=22, color=C.GROUP_COLORS[g],
                       edgecolor="white", linewidth=0.6, zorder=3)
            if (~d["pass_qc"]).any():
                ax.scatter(x[~d["pass_qc"]], y[~d["pass_qc"]], s=40, marker="X",
                           color=C.INK, zorder=4, label="Excluded")
            ax.hlines(y.median(), i - 0.3, i + 0.3, color=C.INK, linewidth=1.2, zorder=4)
        floor = {"library_size": C.QC_MIN_LIBRARY_SIZE * scale,
                 "detected_genes": C.QC_MIN_DETECTED_GENES * scale}.get(col)
        if floor is not None:
            ax.axhline(floor, color=C.INK_SECONDARY, linewidth=0.8, zorder=2)
            ax.text(2.45, floor, " QC floor", va="bottom", ha="right", fontsize=7,
                    color=C.INK_SECONDARY)
        ax.set_xticks(range(len(C.GROUP_ORDER)), C.GROUP_ORDER)
        ax.set_ylabel(label.replace("(count > 0)", "(thousands)") if col == "detected_genes" else label)
        ax.yaxis.grid(True)
        ax.set_axisbelow(True)
    fig.suptitle("Sample-level QC metrics (line = group median; X = excluded sample)",
                 x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    P.save(fig, "qc_sample_metrics", C.QC_FIG_DIR)


def plot_pca(vst: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    top = vst.var(axis=1).sort_values(ascending=False).index[:C.N_TOP_VAR_GENES_PCA]
    X = vst.loc[top].T
    pca = PCA(n_components=5, random_state=C.RANDOM_STATE)
    pcs = pca.fit_transform(X - X.mean(axis=0))
    ve = pca.explained_variance_ratio_ * 100
    coords = pd.DataFrame(pcs, index=X.index, columns=[f"PC{i+1}" for i in range(5)])
    coords = coords.join(meta[["group", "batch", "sex"]].astype(str))

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6))
    for ax, (col, palette, title) in zip(axes, [
            ("group", C.GROUP_COLORS, "Group"),
            ("batch", BATCH_COLORS, "Sequencing batch"),
            ("sex", SEX_COLORS, "Sex")]):
        for lvl, colr in palette.items():
            d = coords[coords[col] == lvl]
            if d.empty:
                continue
            ax.scatter(d["PC1"], d["PC2"], s=26, color=colr, edgecolor="white",
                       linewidth=0.6, label=f"{lvl} (n={len(d)})")
        ax.set_xlabel(f"PC1 ({ve[0]:.1f}%)")
        ax.set_ylabel(f"PC2 ({ve[1]:.1f}%)")
        ax.set_title(f"Coloured by {title.lower()}", loc="left")
        ax.legend(loc="best", handletextpad=0.2)
    fig.suptitle(f"PCA of VST expression (top {C.N_TOP_VAR_GENES_PCA} variable genes)",
                 x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    P.save(fig, "qc_pca_group_batch_sex", C.QC_FIG_DIR)
    coords.attrs["var_explained"] = ve
    return coords, ve


def plot_correlation(vst: pd.DataFrame, meta: pd.DataFrame) -> None:
    top = vst.var(axis=1).sort_values(ascending=False).index[:C.N_TOP_VAR_GENES_PCA]
    corr = np.corrcoef(vst.loc[top].T.values)
    corr = pd.DataFrame(corr, index=vst.columns, columns=vst.columns)
    ann_cols = pd.DataFrame({
        "Group": meta["group"].astype(str).map(C.GROUP_COLORS),
        "Batch": meta["batch"].map(BATCH_COLORS),
        "Sex": meta["sex"].map(SEX_COLORS),
    }, index=vst.columns)
    g = sns.clustermap(corr, cmap=P.sequential_cmap(), row_colors=ann_cols,
                       col_colors=ann_cols, xticklabels=False, yticklabels=False,
                       figsize=(7.5, 7), dendrogram_ratio=0.12,
                       cbar_kws={"label": "Pearson r"}, method="average",
                       metric="correlation")
    g.ax_heatmap.set_xlabel("Samples")
    g.ax_heatmap.set_ylabel("Samples")
    from matplotlib.patches import Patch
    handles = [Patch(color=c, label=l) for l, c in C.GROUP_COLORS.items()]
    handles += [Patch(color=c, label=f"Batch {l}") for l, c in BATCH_COLORS.items()]
    handles += [Patch(color=c, label=l) for l, c in SEX_COLORS.items() if l in set(meta["sex"])]
    g.ax_col_dendrogram.legend(handles=handles, ncol=4, loc="center", bbox_to_anchor=(0.5, 1.15),
                               frameon=False, fontsize=7)
    g.figure.suptitle("Sample-sample correlation (VST, top 500 variable genes)",
                      y=1.04, fontweight="bold")
    P.save(g.figure, "qc_sample_correlation_heatmap", C.QC_FIG_DIR)


def main() -> None:
    P.set_style()
    counts, meta, ann = common.load_processed(qc_pass_only=False)
    print(f"QC on {counts.shape[1]} samples, {counts.shape[0]:,} genes")

    qc = compute_metrics(counts, meta, ann)
    qc.to_csv(C.TABLES_DIR / "qc_metrics.csv")
    summ = qc.groupby("group")[["library_size", "detected_genes", "pct_globin", "pct_mito"]] \
        .median().reindex(C.GROUP_ORDER)
    print("\nMedian QC metrics per group:")
    print(summ.round(2).to_string())
    mad = qc[qc["mad_flag_libsize"] | qc["mad_flag_detected"]]
    print(f"\nInformational MAD flags ({len(mad)} samples, not excluded on this basis):")
    print(mad[["group", "library_size", "detected_genes"]].to_string() if len(mad) else "  none")
    flagged = qc[~qc["pass_qc"]]
    print(f"\nExcluded (< {C.QC_MIN_LIBRARY_SIZE/1e6:.0f}M reads or < "
          f"{C.QC_MIN_DETECTED_GENES:,} detected genes): {len(flagged)}")
    print(flagged[["group", "library_size", "detected_genes"]].to_string() if len(flagged) else "  none")

    (C.PROCESSED_DIR / "samples_pass_qc.txt").write_text("\n".join(qc.index[qc["pass_qc"]]) + "\n")

    plot_metrics(qc)

    genes = common.expressed_genes(counts, meta)
    print(f"\nExpressed genes used for VST/PCA: {len(genes):,}")
    vst = common.vst(counts.loc[genes], meta)
    coords, ve = plot_pca(vst, meta)
    coords.to_csv(C.TABLES_DIR / "qc_pca_coordinates.csv")
    print("PCA variance explained (%):", np.round(ve, 1))
    plot_correlation(vst, meta)
    print("\nQC done. Samples passing QC:", int(qc["pass_qc"].sum()))


if __name__ == "__main__":
    main()
