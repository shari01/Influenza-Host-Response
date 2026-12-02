"""Step 4 - Pathway / GO over-representation analysis on each DEG set (gseapy).

For every contrast, up- and down-regulated DEGs are tested separately against
KEGG 2021, Reactome 2022 and GO Biological Process 2023 (Enrichr libraries,
downloaded once and cached in data/genesets/). Tests are run locally with
gseapy.enrich (hypergeometric) using the *tested genes* as the background
universe - not the whole genome - which avoids inflated significance.
Gene sets are restricted to the background and kept if they contain 10-500
genes. P-values are BH-adjusted within each library x gene-list.

Also computes a per-sample type-I interferon score (mean z-scored VST of the
Reactome "Interferon Alpha/Beta Signaling" genes that pass expression
filtering) to check directly whether interferon signalling separates groups.

Outputs
  results/tables/enrichment_<contrast>.csv     terms with nominal p < 0.05
  results/tables/enrichment_summary.csv        significant term counts
  results/tables/interferon_score.csv          per-sample IFN score
  results/tables/interferon_score_tests.csv    Mann-Whitney tests between groups

Run:  python src/enrichment.py
"""
from __future__ import annotations

import json
import re
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402
import common  # noqa: E402

import gseapy as gp  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

MIN_SET, MAX_SET = 10, 500
IFN_TERM_PATTERN = r"^Interferon Alpha/Beta Signaling"


def get_library(short: str, lib_name: str) -> dict[str, list[str]]:
    cache = C.GENESET_DIR / f"{lib_name}.json"
    if cache.exists():
        return json.loads(cache.read_text())
    print(f"  downloading Enrichr library {lib_name} ...")
    try:
        lib = gp.get_library(name=lib_name, organism="Human")
    except Exception as exc:
        raise RuntimeError(f"Could not download gene-set library {lib_name}: {exc}") from exc
    cache.write_text(json.dumps(lib))
    return lib


def restrict(lib: dict[str, list[str]], universe: set[str]) -> dict[str, list[str]]:
    out = {}
    for term, genes in lib.items():
        g = sorted(set(genes) & universe)
        if MIN_SET <= len(g) <= MAX_SET:
            out[term] = g
    return out


def run_ora(genes: list[str], gene_sets: dict, background: set[str]) -> pd.DataFrame:
    if len(genes) < C.ENRICH_MIN_GENES:
        return pd.DataFrame()
    enr = gp.enrich(gene_list=genes, gene_sets=gene_sets, background=sorted(background),
                    outdir=None, cutoff=1.0, no_plot=True, verbose=False)
    res = enr.results.copy()
    if res.empty:
        return res
    k = len(set(genes) & background)
    res["n_overlap"] = res["Overlap"].str.split("/").str[0].astype(int)
    res["set_size"] = res["Overlap"].str.split("/").str[1].astype(int)
    res["n_query"] = k
    res["gene_ratio"] = res["n_overlap"] / k
    return res


def interferon_score(lib_reactome: dict, background: set[str]) -> None:
    vst = pd.read_csv(C.PROCESSED_DIR / "vst_qcpass.csv.gz", index_col=0)
    _, meta, ann = common.load_processed(qc_pass_only=True)
    sym = ann["label"].reindex(vst.index)
    term = next(t for t in lib_reactome if re.match(IFN_TERM_PATTERN, t))
    ifn_genes = sorted(set(lib_reactome[term]) & background)
    rows = sym[sym.isin(ifn_genes)].index
    z = vst.loc[rows]
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0)
    score = pd.DataFrame({"ifn_score": z.mean(axis=0), "group": meta["group"].astype(str)})
    score.attrs["term"] = term
    score.to_csv(C.TABLES_DIR / "interferon_score.csv")

    tests = []
    for a, b in combinations(C.GROUP_ORDER, 2):
        xa, xb = score.loc[score.group == a, "ifn_score"], score.loc[score.group == b, "ifn_score"]
        u, p = mannwhitneyu(xa, xb, alternative="two-sided")
        tests.append({"group_a": a, "group_b": b, "median_a": xa.median(), "median_b": xb.median(),
                      "U": u, "p_value": p})
    tests = pd.DataFrame(tests)
    tests["p_bonferroni"] = np.minimum(tests["p_value"] * len(tests), 1.0)
    tests["gene_set"] = term
    tests["n_genes"] = len(rows)
    tests.to_csv(C.TABLES_DIR / "interferon_score_tests.csv", index=False)
    print(f"\nType-I IFN score from '{term}' ({len(rows)} expressed genes):")
    print(tests[["group_a", "group_b", "median_a", "median_b", "p_value", "p_bonferroni"]]
          .to_string(index=False, float_format=lambda v: f"{v:.3g}"))


def main() -> None:
    libs = {short: get_library(short, name) for short, name in C.ENRICHR_LIBRARIES.items()}

    summary = []
    background = None
    for num, den in C.CONTRASTS:
        name = C.contrast_name(num, den)
        res = pd.read_csv(C.TABLES_DIR / f"DE_{name}_full.csv", index_col=0)
        tested = res[res["padj"].notna()]
        if background is None:
            # identical across contrasts (same fitted genes); HGNC symbols only
            bg_df = pd.read_csv(C.PROCESSED_DIR / "gene_annotation.csv", index_col=0)
            symbols_with_hgnc = set(bg_df.loc[bg_df["has_symbol"], "label"])
            background = set(tested["symbol"]) & symbols_with_hgnc
            restricted = {s: restrict(l, background) for s, l in libs.items()}
            print(f"Background universe: {len(background):,} tested genes with HGNC symbols")
            for s, l in restricted.items():
                print(f"  {s}: {len(l):,} gene sets with {MIN_SET}-{MAX_SET} genes in background")

        degs = res[res["is_DEG"]]
        lists = {
            f"up_in_{num}": degs.loc[degs["log2FoldChange"] > 0, "symbol"],
            f"up_in_{den}": degs.loc[degs["log2FoldChange"] < 0, "symbol"],
        }
        out = []
        for direction, genes in lists.items():
            genes = sorted(set(genes) & background)
            for short, gs in restricted.items():
                r = run_ora(genes, gs, background)
                n_sig = 0
                if not r.empty:
                    r.insert(0, "library", short)
                    r.insert(1, "direction", direction)
                    out.append(r)
                    n_sig = int((r["Adjusted P-value"] < 0.05).sum())
                summary.append({"contrast": f"{num} vs {den}", "direction": direction,
                                "n_genes": len(genes), "library": short,
                                "terms_FDR_lt_0.05": n_sig})
        if out:
            tab = pd.concat(out, ignore_index=True)
            tab = tab[tab["P-value"] < 0.05].sort_values(["direction", "Adjusted P-value"])
            keep = ["library", "direction", "Term", "Overlap", "n_overlap", "set_size",
                    "n_query", "gene_ratio", "P-value", "Adjusted P-value", "Odds Ratio",
                    "Combined Score", "Genes"]
            tab[keep].to_csv(C.TABLES_DIR / f"enrichment_{name}.csv", index=False)
            print(f"\n{num} vs {den} - top terms per direction (FDR):")
            for d, sub in tab.groupby("direction"):
                print(f"  [{d}]")
                for _, row in sub.head(8).iterrows():
                    print(f"    {row['library']:<8} {row['Term'][:70]:<70} "
                          f"FDR={row['Adjusted P-value']:.2e} ({row['Overlap']})")

    pd.DataFrame(summary).to_csv(C.TABLES_DIR / "enrichment_summary.csv", index=False)
    print("\n" + pd.DataFrame(summary).to_string(index=False))

    interferon_score(libs["Reactome"], background)


if __name__ == "__main__":
    main()
