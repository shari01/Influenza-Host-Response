"""Shared loaders and transforms used by several pipeline steps."""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

import config as C


def n_cpus() -> int:
    return max(1, min(8, (os.cpu_count() or 2) - 1))


def load_processed(qc_pass_only: bool = True):
    """Return (counts genes x samples, metadata, gene annotation)."""
    counts = pd.read_csv(C.PROCESSED_DIR / "counts_3groups.csv.gz", index_col=0)
    meta = pd.read_csv(C.PROCESSED_DIR / "metadata_3groups.csv", index_col=0,
                       dtype={"batch": str, "subject_id": str})
    meta["group"] = pd.Categorical(meta["group"], categories=C.GROUP_ORDER)
    ann = pd.read_csv(C.PROCESSED_DIR / "gene_annotation.csv", index_col=0)
    if qc_pass_only:
        keep_file = C.PROCESSED_DIR / "samples_pass_qc.txt"
        if not keep_file.exists():
            raise FileNotFoundError("Run qc.py first (samples_pass_qc.txt missing).")
        keep = [s.strip() for s in keep_file.read_text().splitlines() if s.strip()]
        meta = meta.loc[keep]
    counts = counts[meta.index]
    return counts, meta, ann


def expressed_genes(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.Index:
    """Genes with >= MIN_COUNT reads in at least (smallest group size) samples."""
    min_n = int(meta["group"].value_counts().loc[lambda s: s > 0].min())
    keep = (counts >= C.MIN_COUNT).sum(axis=1) >= min_n
    return counts.index[keep]


def vst(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Blind variance-stabilising transform via PyDESeq2. Returns genes x samples."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference

    dds = DeseqDataSet(
        counts=counts.T.astype(int),
        metadata=meta[["group"]].astype(str),
        design="~group",
        inference=DefaultInference(n_cpus=n_cpus()),
        quiet=True,
    )
    dds.vst(use_design=False)   # blind to group, like DESeq2 vst(blind=TRUE)
    mat = dds.layers["vst_counts"]
    return pd.DataFrame(np.asarray(mat).T, index=counts.index, columns=counts.columns)


def log_cpm(counts: pd.DataFrame, prior: float = 1.0) -> pd.DataFrame:
    lib = counts.sum(axis=0)
    return np.log2(counts.div(lib, axis=1) * 1e6 + prior)


def symbol_map(ann: pd.DataFrame) -> pd.Series:
    return ann["label"]
