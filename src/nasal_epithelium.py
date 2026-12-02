"""Optional extension - GSE137747: influenza-infected human nasal epithelium.

In-vitro differentiated nasal epithelial cells from 10 donors, sampled at 0 h
(uninfected) and 8 / 24 / 48 h after H3N2 influenza infection (Tan et al.,
Cells 2019; PMID 31461941). This step asks whether the interferon programme
seen in BLOOD of influenza patients (GSE161731) is also induced at the site of
infection, and how the two tissues' responses compare.

Metadata caveat (handled, not guessed): for donors S19-1, S02-1 and 33-3 the
third sample's GEO *title* says "48h" while its *characteristics* field says
"24h". These 3 samples are excluded from all contrasts; the remaining labels
are consistent.

Model: PyDESeq2 ~ donor + time (paired by donor). Contrasts 8h, 24h and 48h
vs 0h. DEG = padj < 0.05 and |log2FC| > 1.

Outputs (results/tables/nasal_*, results/figures/fig9_*, fig10_*)

Run:  python src/nasal_epithelium.py
"""
from __future__ import annotations

import gzip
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
from data_download import download, load_gene_annotation  # noqa: E402
from enrichment import IFN_TERM_PATTERN, restrict, run_ora  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.default_inference import DefaultInference  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402
from scipy.stats import hypergeom, spearmanr, wilcoxon  # noqa: E402

ACC = "GSE137747"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE137nnn/GSE137747/"
RAW = C.RAW_DIR / ACC
TIMES = ["0h", "8h", "24h", "48h"]
TIME_COLORS = {"0h": "#c2c2c2", "8h": "#9dc8f7", "24h": "#338ced", "48h": "#0e3d7e"}


def parse_series_matrix(path: Path) -> pd.DataFrame:
    fields = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\n").split("\t")
            key, vals = parts[0], [v.strip('"') for v in parts[1:]]
            fields.setdefault(key, []).append(vals)
    n = len(fields["!Sample_geo_accession"][0])
    rows = []
    for i in range(n):
        row = {"gsm": fields["!Sample_geo_accession"][0][i], "title": fields["!Sample_title"][0][i]}
        for vals in fields.get("!Sample_characteristics_ch1", []):
            k, _, v = vals[i].partition(": ")
            row[k] = v
        for vals in fields.get("!Sample_description", []):
            if re.fullmatch(r"RHP\d+", vals[i]):
                row["library"] = vals[i]
        rows.append(row)
    meta = pd.DataFrame(rows).rename(columns={"timepoint post influenza infection": "time"})
    meta["time_from_title"] = meta["title"].str.extract(r"(\d+h)\s*$")[0]
    meta["label_conflict"] = meta["time"] != meta["time_from_title"]
    return meta


def load_counts(path: Path) -> pd.DataFrame:
    c = pd.read_csv(path, sep="\t", index_col=0)
    c = c.drop(columns=[x for x in ["Chr", "Start", "End", "Strand", "Length"] if x in c.columns])
    c.columns = [x.replace(".bam", "") for x in c.columns]
    c.index = c.index.str.replace(r"\.\d+$", "", regex=True)
    c = c.groupby(level=0).sum()          # collapse PAR_Y duplicates after version strip
    return c.round().astype(np.int64)


def ifn_gene_set(background: set[str]) -> tuple[str, list[str]]:
    lib = json.loads((C.GENESET_DIR / f"{C.ENRICHR_LIBRARIES['Reactome']}.json").read_text())
    term = next(t for t in lib if re.match(IFN_TERM_PATTERN, t))
    return term, sorted(set(lib[term]) & background)


def main() -> None:
    P.set_style()
    RAW.mkdir(parents=True, exist_ok=True)
    print(f"Fetching {ACC} ...")
    cpath = download(BASE + "suppl/GSE137747_genecounts_final.txt.gz", RAW / "GSE137747_genecounts_final.txt.gz")
    mpath = download(BASE + "matrix/GSE137747_series_matrix.txt.gz", RAW / "GSE137747_series_matrix.txt.gz")
    hgnc = C.RAW_DIR / C.HGNC_FILE

    meta = parse_series_matrix(mpath)
    print("\nTime points (characteristics field) x label conflict with title:")
    print(pd.crosstab(meta["time"], meta["label_conflict"]).to_string())
    meta.to_csv(C.TABLES_DIR / "nasal_sample_metadata.csv", index=False)
    conflicts = meta[meta["label_conflict"]]
    print(f"Excluding {len(conflicts)} samples with title/characteristics conflict: "
          f"{conflicts['title'].tolist()}")

    counts = load_counts(cpath)
    meta = meta[~meta["label_conflict"]].set_index("library")
    missing = set(meta.index) - set(counts.columns)
    if missing:
        raise ValueError(f"Libraries without counts: {missing}")
    counts = counts[meta.index]
    meta["time"] = pd.Categorical(meta["time"], categories=TIMES)
    print("\nSamples analysed per time point:")
    print(meta["time"].value_counts().reindex(TIMES).to_string())
    print(f"Donors: {meta['donor'].nunique()}")

    ann = load_gene_annotation(hgnc, counts.index)
    min_n = int(meta["time"].value_counts().min())
    keep = (counts >= C.MIN_COUNT).sum(axis=1) >= min_n
    counts = counts.loc[keep]
    print(f"Genes after pre-filter: {len(counts):,}")

    inference = DefaultInference(n_cpus=common.n_cpus())
    md = meta[["donor", "time"]].astype(str)
    md["time"] = pd.Categorical(md["time"], categories=TIMES)
    dds = DeseqDataSet(counts=counts.T, metadata=md, design="~donor + time",
                       refit_cooks=True, inference=inference, quiet=True)
    dds.deseq2()

    blood = pd.read_csv(C.TABLES_DIR / "DE_Influenza_vs_Healthy_full.csv", index_col=0)
    blood_up = set(blood.index[blood["is_DEG"] & (blood["log2FoldChange"] > 0)])
    bg_sym = set(ann.loc[ann["has_symbol"], "label"])
    term, ifn_genes = ifn_gene_set(bg_sym)
    reactome = json.loads((C.GENESET_DIR / f"{C.ENRICHR_LIBRARIES['Reactome']}.json").read_text())
    gobp = json.loads((C.GENESET_DIR / f"{C.ENRICHR_LIBRARIES['GO_BP']}.json").read_text())

    summary, overlap_rows, enr_rows, res_all = [], [], [], {}
    for t in TIMES[1:]:
        ds = DeseqStats(dds, contrast=["time", t, "0h"], alpha=C.PADJ_THRESHOLD,
                        inference=inference, quiet=True)
        ds.summary()
        res = ds.results_df.join(ann[["label", "name"]]).rename(columns={"label": "symbol", "name": "gene_name"})
        res["is_DEG"] = (res["padj"] < C.PADJ_THRESHOLD) & (res["log2FoldChange"].abs() > C.LFC_THRESHOLD)
        res = res.sort_values("padj")
        res.index.name = "gene_id"
        res.to_csv(C.TABLES_DIR / f"nasal_DE_{t}_vs_0h_full.csv")
        res[res["is_DEG"]].to_csv(C.TABLES_DIR / f"nasal_DE_{t}_vs_0h_DEGs.csv")
        res_all[t] = res
        up = res[res["is_DEG"] & (res["log2FoldChange"] > 0)]
        dn = res[res["is_DEG"] & (res["log2FoldChange"] < 0)]
        summary.append({"contrast": f"{t} vs 0h", "n_donors": int(md.loc[md["time"] == t, "donor"].nunique()),
                        "genes_tested": int(res["padj"].notna().sum()),
                        "DEGs_up": len(up), "DEGs_down": len(dn)})

        # overlap with the blood influenza-up signature (genes tested in both)
        common_ids = res.index[res["padj"].notna()].intersection(blood.index[blood["padj"].notna()])
        nasal_up = set(up.index) & set(common_ids)
        b_up = blood_up & set(common_ids)
        k = len(nasal_up & b_up)
        p = hypergeom.sf(k - 1, len(common_ids), len(b_up), len(nasal_up)) if k else 1.0
        j = res.loc[common_ids, "log2FoldChange"]
        rho_all = spearmanr(j, blood.loc[common_ids, "log2FoldChange"]).statistic
        isg_ids = res.index[res["symbol"].isin(ifn_genes)].intersection(common_ids)
        rho_isg = spearmanr(res.loc[isg_ids, "log2FoldChange"], blood.loc[isg_ids, "log2FoldChange"]).statistic
        isg_up = int((res.loc[isg_ids, "is_DEG"] & (res.loc[isg_ids, "log2FoldChange"] > 0)).sum())
        overlap_rows.append({
            "nasal_contrast": f"{t} vs 0h", "genes_in_common": len(common_ids),
            "nasal_up": len(nasal_up), "blood_flu_up": len(b_up), "overlap_up": k,
            "expected_overlap": round(len(nasal_up) * len(b_up) / len(common_ids), 1),
            "hypergeom_p": p, "spearman_LFC_all_common": round(rho_all, 3),
            "IFNab_genes": len(isg_ids), "IFNab_genes_up_nasal": isg_up,
            "spearman_LFC_IFNab_genes": round(rho_isg, 3),
            "overlap_genes_top": ";".join(res.loc[sorted(nasal_up & b_up, key=lambda g: res.loc[g, "padj"])][:40]["symbol"]),
        })

        # pathway ORA on nasal up-regulated genes
        background = set(res.loc[res["padj"].notna(), "symbol"]) & bg_sym
        genes = sorted(set(up["symbol"]) & background)
        for short, lib in [("Reactome", reactome), ("GO_BP", gobp)]:
            r = run_ora(genes, restrict(lib, background), background)
            if not r.empty:
                r = r[r["Adjusted P-value"] < 0.05].sort_values("Adjusted P-value").head(15)
                r.insert(0, "contrast", f"{t} vs 0h")
                r.insert(1, "library", short)
                enr_rows.append(r[["contrast", "library", "Term", "Overlap", "Adjusted P-value", "Genes"]])

    summary = pd.DataFrame(summary)
    overlap = pd.DataFrame(overlap_rows)
    summary.to_csv(C.TABLES_DIR / "nasal_DE_summary.csv", index=False)
    overlap.to_csv(C.TABLES_DIR / "nasal_blood_overlap.csv", index=False)
    if enr_rows:
        pd.concat(enr_rows).to_csv(C.TABLES_DIR / "nasal_enrichment_up.csv", index=False)
    print("\nNasal DE summary:\n" + summary.to_string(index=False))
    print("\nOverlap with blood Influenza-vs-Healthy up-genes:")
    print(overlap.drop(columns="overlap_genes_top").to_string(index=False))
    if enr_rows:
        e = pd.concat(enr_rows)
        for t, sub in e.groupby("contrast", sort=False):
            print(f"\n  top nasal terms {t}:")
            for _, r in sub.head(5).iterrows():
                print(f"    {r['library']:<8} {r['Term'][:70]:<70} FDR={r['Adjusted P-value']:.1e}")

    # ---- IFN score over time (paired by donor) ------------------------------
    vst = common.vst(counts, meta.assign(group=meta["time"].astype(str)))
    sym = ann["label"].reindex(vst.index)
    rows = sym[sym.isin(ifn_genes)].index
    z = vst.loc[rows]
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0)
    score = pd.DataFrame({"ifn_score": z.mean(axis=0), "donor": meta["donor"], "time": meta["time"].astype(str)})
    score.to_csv(C.TABLES_DIR / "nasal_ifn_score.csv")
    piv = score.pivot(index="donor", columns="time", values="ifn_score")
    tests = []
    for t in TIMES[1:]:
        d = piv[["0h", t]].dropna()
        w = wilcoxon(d[t], d["0h"])
        tests.append({"comparison": f"{t} vs 0h", "n_donors": len(d), "median_0h": d["0h"].median(),
                      f"median_t": d[t].median(), "wilcoxon_p": w.pvalue})
    tests = pd.DataFrame(tests)
    tests.to_csv(C.TABLES_DIR / "nasal_ifn_score_tests.csv", index=False)
    print(f"\nNasal IFN score ({len(rows)} genes of '{term}'), paired Wilcoxon vs 0h:")
    print(tests.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    # ---- Figures ------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(4.6, 3.8))
    xs = {t: i for i, t in enumerate(TIMES)}
    for donor, r in piv.iterrows():
        pts = [(xs[t], r[t]) for t in TIMES if not pd.isna(r.get(t))]
        ax.plot(*zip(*pts), color=C.AXIS, linewidth=0.8, zorder=1)
    for t in TIMES:
        v = score.loc[score["time"] == t, "ifn_score"]
        ax.scatter([xs[t]] * len(v), v, s=26, color=TIME_COLORS[t], edgecolor="white", linewidth=0.6, zorder=3)
        ax.hlines(v.median(), xs[t] - 0.25, xs[t] + 0.25, color=C.INK, linewidth=1.4, zorder=4)
    ax.set_xticks(range(len(TIMES)), [f"{t}\n(n={int((score['time'] == t).sum())})" for t in TIMES])
    ax.set_xlabel("Time after influenza infection")
    ax.set_ylabel("Type-I IFN score\n(mean z-scored VST)")
    ax.set_title("Nasal epithelium (GSE137747): IFN-α/β genes\nlines connect samples from the same donor",
                 loc="left", fontsize=9)
    ax.yaxis.grid(True)
    ax.set_axisbelow(True)
    P.save(fig, "fig9_nasal_ifn_timecourse")

    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, t in zip(axes, TIMES[1:]):
        res = res_all[t]
        common_ids = res.index[res["padj"].notna()].intersection(blood.index[blood["padj"].notna()])
        x = blood.loc[common_ids, "log2FoldChange"]
        y = res.loc[common_ids, "log2FoldChange"]
        isg = res.loc[common_ids, "symbol"].isin(ifn_genes)
        ax.scatter(x[~isg], y[~isg], s=4, color=C.NS_COLOR, alpha=0.4, linewidth=0, rasterized=True,
                   label="Other genes")
        ax.scatter(x[isg], y[isg], s=18, color=C.UP_COLOR, edgecolor="white", linewidth=0.4, zorder=3,
                   label=f"IFN-α/β genes (n={int(isg.sum())})")
        for g in res.loc[common_ids][isg].nlargest(6, "log2FoldChange").index:
            ax.annotate(res.loc[g, "symbol"], (x[g], y[g]), fontsize=6.5, xytext=(3, 2),
                        textcoords="offset points")
        o = overlap.set_index("nasal_contrast").loc[f"{t} vs 0h"]
        ax.axhline(0, color=C.AXIS, linewidth=0.6, zorder=0)
        ax.axvline(0, color=C.AXIS, linewidth=0.6, zorder=0)
        ax.set_title(f"Nasal {t} vs 0h", loc="left")
        ax.text(0.02, 0.98, f"Spearman ρ (IFN genes) = {o['spearman_LFC_IFNab_genes']:.2f}\n"
                f"ρ (all genes) = {o['spearman_LFC_all_common']:.2f}",
                transform=ax.transAxes, va="top", fontsize=7, color=C.INK_SECONDARY)
        ax.set_xlabel("Blood log2FC (Influenza / Healthy)")
    axes[0].set_ylabel("Nasal epithelium log2FC (t / 0h)")
    axes[-1].legend(loc="lower right", fontsize=7)
    fig.suptitle("Cross-tissue comparison: blood (GSE161731) vs infected nasal epithelium (GSE137747)",
                 x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    P.save(fig, "fig10_blood_vs_nasal_lfc")
    print("\nNasal extension done.")


if __name__ == "__main__":
    main()
