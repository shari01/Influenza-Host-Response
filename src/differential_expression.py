"""Step 3 - Differential expression with PyDESeq2 (Python port of DESeq2).

Model: counts ~ batch + sex + group  (negative binomial GLM, Wald tests)
Contrasts (numerator vs denominator; log2FC > 0 = higher in numerator):
    Influenza vs Healthy
    Bacterial vs Healthy
    Influenza vs Bacterial
DEG definition: padj < 0.05 (Benjamini-Hochberg) and |log2FC| > 1.

Outputs
  results/tables/DE_<contrast>_full.csv     every tested gene
  results/tables/DE_<contrast>_DEGs.csv     filtered DEGs, sorted by padj
  results/tables/DE_summary.csv             counts of up/down DEGs
  results/tables/DE_overlap.csv             shared vs contrast-specific DEGs
  data/processed/vst_qcpass.csv.gz          VST matrix used for heatmaps/PCA
  data/processed/normalized_counts.csv.gz   DESeq2 size-factor-normalised counts

Run:  python src/differential_expression.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402
import common  # noqa: E402

from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.default_inference import DefaultInference  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402


def design_formula() -> str:
    return "~" + " + ".join(C.DESIGN_FACTORS)


def fit_deseq(counts: pd.DataFrame, meta: pd.DataFrame, inference) -> DeseqDataSet:
    md = meta[C.DESIGN_FACTORS].astype(str).copy()
    # Make Healthy the reference level of `group` (affects only coefficient names)
    md["group"] = pd.Categorical(md["group"], categories=C.GROUP_ORDER)
    dds = DeseqDataSet(
        counts=counts.T.astype(int),
        metadata=md,
        design=design_formula(),
        refit_cooks=True,
        inference=inference,
        quiet=True,
    )
    dds.deseq2()
    return dds


def run_contrast(dds, num: str, den: str, ann: pd.DataFrame, inference) -> pd.DataFrame:
    ds = DeseqStats(dds, contrast=["group", num, den], alpha=C.PADJ_THRESHOLD,
                    cooks_filter=True, independent_filter=True,
                    inference=inference, quiet=True)
    ds.summary()
    res = ds.results_df.copy()
    res.index.name = "gene_id"
    res = res.join(ann[["label", "name", "locus_group", "location"]])
    res = res.rename(columns={"label": "symbol", "name": "gene_name"})
    cols = ["symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
            "gene_name", "locus_group", "location"]
    res = res[cols].sort_values(["padj", "pvalue"], na_position="last")
    res["direction"] = np.where(res["log2FoldChange"] > 0, f"up_in_{num}", f"up_in_{den}")
    res["is_DEG"] = (res["padj"] < C.PADJ_THRESHOLD) & (res["log2FoldChange"].abs() > C.LFC_THRESHOLD)
    return res


def main() -> None:
    counts, meta, ann = common.load_processed(qc_pass_only=True)
    print(f"DE on {counts.shape[1]} samples:")
    print(meta["group"].value_counts().reindex(C.GROUP_ORDER).to_string())

    genes = common.expressed_genes(counts, meta)
    counts = counts.loc[genes]
    print(f"Genes after pre-filter (>= {C.MIN_COUNT} reads in >= smallest-group-n samples): "
          f"{len(genes):,}")
    print(f"Design: {design_formula()}")

    inference = DefaultInference(n_cpus=common.n_cpus())
    dds = fit_deseq(counts, meta, inference)

    summary_rows, deg_sets = [], {}
    for num, den in C.CONTRASTS:
        name = C.contrast_name(num, den)
        res = run_contrast(dds, num, den, ann, inference)
        res.to_csv(C.TABLES_DIR / f"DE_{name}_full.csv")
        degs = res[res["is_DEG"]]
        degs.to_csv(C.TABLES_DIR / f"DE_{name}_DEGs.csv")
        deg_sets[name] = set(degs.index)
        n_up = int((degs["log2FoldChange"] > 0).sum())
        n_down = int((degs["log2FoldChange"] < 0).sum())
        summary_rows.append({
            "contrast": f"{num} vs {den}",
            "genes_tested": int(res["padj"].notna().sum()),
            "padj_lt_0.05": int((res["padj"] < C.PADJ_THRESHOLD).sum()),
            "DEGs_total": len(degs),
            f"DEGs_up (higher in numerator)": n_up,
            f"DEGs_down (higher in denominator)": n_down,
        })
        top = degs.head(10)[["symbol", "log2FoldChange", "padj"]]
        print(f"\n{num} vs {den}: {len(degs)} DEGs ({n_up} up, {n_down} down). Top 10:")
        print(top.to_string(float_format=lambda v: f"{v:.3g}"))

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(C.TABLES_DIR / "DE_summary.csv", index=False)
    print("\n" + summary.to_string(index=False))

    # Overlap: genes shared by both infection-vs-healthy contrasts vs specific
    fi, bh = deg_sets["Influenza_vs_Healthy"], deg_sets["Bacterial_vs_Healthy"]
    overlap = pd.DataFrame([
        {"set": "Influenza_vs_Healthy only", "n": len(fi - bh)},
        {"set": "Bacterial_vs_Healthy only", "n": len(bh - fi)},
        {"set": "Shared (both vs Healthy)", "n": len(fi & bh)},
        {"set": "Influenza_vs_Bacterial", "n": len(deg_sets["Influenza_vs_Bacterial"])},
    ])
    overlap.to_csv(C.TABLES_DIR / "DE_overlap.csv", index=False)
    print("\nDEG overlap:\n" + overlap.to_string(index=False))

    # Expression matrices for downstream plotting
    norm = pd.DataFrame(dds.layers["normed_counts"].T, index=counts.index, columns=counts.columns)
    norm.to_csv(C.PROCESSED_DIR / "normalized_counts.csv.gz")
    vst = common.vst(counts, meta)
    vst.to_csv(C.PROCESSED_DIR / "vst_qcpass.csv.gz")
    print("\nSaved normalised counts and VST matrix.")


if __name__ == "__main__":
    main()
