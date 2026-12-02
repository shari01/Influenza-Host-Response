"""Step 1 - Download GSE161731 counts + metadata from GEO and cache them locally.

What this script does
---------------------
1. Downloads the raw gene-level count matrix and its sample key from the GEO
   supplementary FTP folder (skipped if already cached in data/raw/).
2. Downloads the HGNC complete set to map Ensembl gene IDs to approved symbols.
3. Prints the *actual* cohort labels and sample counts found in the metadata
   (nothing is assumed), and writes them to results/tables/.
4. Subsets to the three cohorts analysed here (Influenza, Bacterial, healthy),
   checks that every metadata row has a matching count column, and writes the
   analysis-ready matrices to data/processed/.

Run:  python src/data_download.py
"""
from __future__ import annotations

import gzip
import shutil
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402


# ---------------------------------------------------------------------------
# Download helpers
# ---------------------------------------------------------------------------
def download(url: str, dest: Path, retries: int = 3, timeout: int = 300) -> Path:
    """Download `url` to `dest` unless it is already cached. Raises on failure."""
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  [cached] {dest.name}")
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        try:
            print(f"  [download] {url}  (attempt {attempt})")
            req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
            with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as fh:
                shutil.copyfileobj(r, fh)
            tmp.replace(dest)
            return dest
        except Exception as exc:  # network errors are reported, never masked
            print(f"    failed: {exc}")
            if attempt == retries:
                raise RuntimeError(
                    f"Could not download {url}. No data will be simulated - "
                    "check your connection and re-run."
                ) from exc
            time.sleep(5 * attempt)
    return dest


def verify_gzip(path: Path) -> None:
    with gzip.open(path, "rb") as fh:
        fh.read(1024)


def fetch_all() -> dict[str, Path]:
    print(f"Fetching {C.GEO_ACCESSION} from GEO ...")
    paths = {}
    for key, fname in C.GEO_FILES.items():
        p = download(C.GEO_SUPPL_URL + fname, C.RAW_DIR / fname)
        verify_gzip(p)
        paths[key] = p
    paths["hgnc"] = download(C.HGNC_URL, C.RAW_DIR / C.HGNC_FILE)
    return paths


# ---------------------------------------------------------------------------
# Loading / tidying
# ---------------------------------------------------------------------------
def load_counts(path: Path) -> pd.DataFrame:
    counts = pd.read_csv(path, index_col=0)
    counts.index.name = "gene_id"
    if not np.allclose(counts.values, np.round(counts.values)):
        raise ValueError("Count matrix contains non-integer values - not raw counts.")
    return counts.round().astype(np.int64)


def load_metadata(path: Path) -> pd.DataFrame:
    meta = pd.read_csv(path, dtype={"rna_id": str, "subject_id": str, "batch": str})
    meta = meta.rename(columns={"gender": "sex"})
    return meta


def load_gene_annotation(path: Path, gene_ids: pd.Index) -> pd.DataFrame:
    hgnc = pd.read_csv(
        path, sep="\t", dtype=str,
        usecols=["symbol", "name", "locus_group", "location", "ensembl_gene_id"],
    ).dropna(subset=["ensembl_gene_id"])
    hgnc = hgnc.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    ann = pd.DataFrame(index=gene_ids)
    ann.index.name = "gene_id"
    ann = ann.join(hgnc, how="left")
    ann["has_symbol"] = ann["symbol"].notna()
    # Unmapped IDs keep their Ensembl ID as label so nothing is silently dropped
    ann["label"] = ann["symbol"].fillna(pd.Series(ann.index, index=ann.index))
    return ann


def summarise_cohorts(meta: pd.DataFrame) -> pd.DataFrame:
    """Sample counts per cohort label exactly as written in the GEO metadata."""
    tab = (
        meta.groupby("cohort", dropna=False)
        .agg(n_samples=("rna_id", "size"), n_subjects=("subject_id", "nunique"))
        .sort_values("n_samples", ascending=False)
    )
    return tab


def demographics(meta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for g in C.GROUP_ORDER:
        m = meta[meta["group"] == g]
        age = pd.to_numeric(m["age"], errors="coerce")
        rows.append({
            "group": g,
            "n": len(m),
            "age_median": age.median(),
            "age_IQR": f"{age.quantile(.25):.0f}-{age.quantile(.75):.0f}",
            "age_range": f"{age.min():.0f}-{age.max():.0f}",
            "female_n": int((m["sex"] == "Female").sum()),
            "female_pct": round(100 * (m["sex"] == "Female").mean(), 1),
            "batch1_n": int((m["batch"] == "1").sum()),
            "batch2_n": int((m["batch"] == "2").sum()),
        })
    return pd.DataFrame(rows)


def main() -> None:
    paths = fetch_all()

    counts = load_counts(paths["counts"])
    meta_all = load_metadata(paths["counts_key"])
    print(f"\nCount matrix: {counts.shape[0]:,} genes x {counts.shape[1]} samples")
    print(f"Metadata rows: {len(meta_all)}; columns: {list(meta_all.columns)}")

    # ---- 1. Report the real labels before doing anything else --------------
    cohort_tab = summarise_cohorts(meta_all)
    print("\nCohort labels found in GEO metadata (column 'cohort'):")
    print(cohort_tab.to_string())
    cohort_tab.to_csv(C.TABLES_DIR / "geo_cohort_summary.csv")

    missing_cols = set(meta_all["rna_id"]) - set(counts.columns)
    if missing_cols:
        raise ValueError(f"{len(missing_cols)} metadata samples have no count column.")

    expected = set(C.COHORT_TO_GROUP)
    found = set(meta_all["cohort"].dropna())
    if not expected <= found:
        raise ValueError(
            f"Expected cohort labels {sorted(expected)} not all present; found "
            f"{sorted(found)}. Update COHORT_TO_GROUP in config.py."
        )

    # ---- 2. Subset to the three analysed groups -----------------------------
    meta = meta_all[meta_all["cohort"].isin(expected)].copy()
    meta["group"] = meta["cohort"].map(C.COHORT_TO_GROUP)
    dup = meta["subject_id"].duplicated(keep=False)
    if dup.any():
        raise ValueError("Repeated subjects within analysed groups: "
                         f"{meta.loc[dup, 'subject_id'].unique()}")
    meta = meta.set_index("rna_id")
    meta.index.name = "sample_id"
    meta["sex"] = meta["sex"].fillna("Unknown")
    meta["group"] = pd.Categorical(meta["group"], categories=C.GROUP_ORDER)
    meta = meta.sort_values(["group", "batch"])
    sub_counts = counts[meta.index]

    print("\nSamples retained for this analysis:")
    print(meta["group"].value_counts().reindex(C.GROUP_ORDER).to_string())

    demo = demographics(meta)
    print("\nDemographics:")
    print(demo.to_string(index=False))
    demo.to_csv(C.TABLES_DIR / "sample_demographics.csv", index=False)

    ann = load_gene_annotation(paths["hgnc"], sub_counts.index)
    print(f"\nGenes with an HGNC symbol: {ann['has_symbol'].sum():,} / {len(ann):,}")

    # ---- 3. Write processed outputs ----------------------------------------
    sub_counts.to_csv(C.PROCESSED_DIR / "counts_3groups.csv.gz")
    meta.to_csv(C.PROCESSED_DIR / "metadata_3groups.csv")
    ann.to_csv(C.PROCESSED_DIR / "gene_annotation.csv")
    meta.reset_index()[["sample_id", "subject_id", "group", "age", "sex", "race", "batch"]] \
        .to_csv(C.TABLES_DIR / "sample_metadata.csv", index=False)
    print(f"\nWrote processed data to {C.PROCESSED_DIR}")


if __name__ == "__main__":
    main()
