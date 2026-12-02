"""Central configuration: paths, dataset identifiers, group labels and thresholds.

Every other module imports from here so that a single edit changes the whole
pipeline consistently.
"""
from __future__ import annotations

from pathlib import Path

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"
GENESET_DIR = DATA_DIR / "genesets"
RESULTS_DIR = PROJECT_ROOT / "results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
QC_FIG_DIR = FIGURES_DIR / "qc"

for _d in (RAW_DIR, PROCESSED_DIR, GENESET_DIR, TABLES_DIR, FIGURES_DIR, QC_FIG_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Dataset: GSE161731 (McClain et al., Nat Commun 2021)
# Whole-blood bulk RNA-seq: COVID-19, seasonal coronavirus, influenza,
# bacterial pneumonia and healthy controls.
# ---------------------------------------------------------------------------
GEO_ACCESSION = "GSE161731"
GEO_PAGE_URL = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={GEO_ACCESSION}"
GEO_SUPPL_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161731/suppl/"

GEO_FILES = {
    "counts": "GSE161731_counts.csv.gz",          # raw gene-level read counts (Ensembl IDs)
    "counts_key": "GSE161731_counts_key.csv.gz",  # sample metadata matching the count columns
}

# HGNC complete set: Ensembl gene ID -> approved symbol, locus group, location
HGNC_URL = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/"
    "hgnc_complete_set.txt"
)
HGNC_FILE = "hgnc_complete_set.txt"

# ---------------------------------------------------------------------------
# Groups. Keys are the labels exactly as they appear in the GEO metadata
# column `cohort`; values are the display labels used throughout the analysis.
# (Verified against the downloaded metadata - see data_download.py output.)
# ---------------------------------------------------------------------------
COHORT_TO_GROUP = {
    "Influenza": "Influenza",
    "Bacterial": "Bacterial",
    "healthy": "Healthy",
}
GROUP_ORDER = ["Healthy", "Influenza", "Bacterial"]
REFERENCE_GROUP = "Healthy"

# Contrasts: (numerator, denominator). log2FC > 0 means higher in numerator.
CONTRASTS = [
    ("Influenza", "Healthy"),
    ("Bacterial", "Healthy"),
    ("Influenza", "Bacterial"),
]


def contrast_name(num: str, den: str) -> str:
    return f"{num}_vs_{den}"


# ---------------------------------------------------------------------------
# Thresholds
# ---------------------------------------------------------------------------
PADJ_THRESHOLD = 0.05
LFC_THRESHOLD = 1.0           # |log2 fold change|
MIN_COUNT = 10                # pre-filter: gene needs >= MIN_COUNT reads ...
# ... in at least as many samples as the smallest group (set at runtime)

# DESeq2 design: technical batch and sex as covariates, group as the
# variable of interest.
DESIGN_FACTORS = ["batch", "sex", "group"]

# QC. Exclusion uses absolute floors appropriate for ~50M-read whole-blood
# libraries. A robust MAD rule (> 3 MADs below the median) is also computed
# and reported, but is informational only: on this dataset it flagged four
# healthy samples with 27-33M reads that cluster normally in PCA (see
# docs/methods.md), so it was not used for exclusion.
QC_MIN_LIBRARY_SIZE = 15_000_000
QC_MIN_DETECTED_GENES = 10_000
QC_MAD_CUTOFF = 3.0
N_TOP_VAR_GENES_PCA = 500

# Enrichment (Enrichr libraries, run locally with a custom background)
ENRICHR_LIBRARIES = {
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022",
    "GO_BP": "GO_Biological_Process_2023",
}
ENRICH_MIN_GENES = 5          # skip a direction with fewer DEGs than this

# Classifier
CLASSIFIER_POSITIVE = "Influenza"
CLASSIFIER_NEGATIVE = "Bacterial"
RANDOM_STATE = 42
TEST_SIZE = 0.30
OUTER_FOLDS = 5
OUTER_REPEATS = 10
INNER_FOLDS = 4
N_PERMUTATIONS = 200

# ---------------------------------------------------------------------------
# Plot style (validated categorical slots 1-3 for the three groups;
# blue <-> red diverging with grey midpoint)
# ---------------------------------------------------------------------------
GROUP_COLORS = {
    "Influenza": "#257de0",   # blue
    "Bacterial": "#f47230",   # orange
    "Healthy": "#00b894",     # aqua
}
UP_COLOR = "#ec4647"
DOWN_COLOR = "#257de0"
NS_COLOR = "#c2c2c2"
INK = "#191919"
INK_SECONDARY = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
DIVERGING_MID = "#efefef"
SEQ_BLUE = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
FIG_DPI = 300
