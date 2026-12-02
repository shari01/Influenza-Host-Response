# data/

Nothing in this folder except this file is tracked by git. Running
`python run_pipeline.py` (or `python src/data_download.py`) fills it:

| Path | Content |
|---|---|
| `raw/GSE161731_counts.csv.gz` | raw gene-level counts from the GEO supplementary FTP |
| `raw/GSE161731_counts_key.csv.gz` | sample metadata (cohort, age, sex, batch, ...) |
| `raw/hgnc_complete_set.txt` | HGNC table mapping Ensembl IDs to gene symbols |
| `processed/` | the 3-group count matrix, metadata, VST and normalised counts |
| `genesets/` | cached Enrichr gene-set libraries (KEGG, Reactome, GO BP) |

Source: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161731>
