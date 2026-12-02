# Methods

All steps are implemented in Python 3.12 (`src/`) and run end-to-end with
`python run_pipeline.py`. Parameters live in [`src/config.py`](../src/config.py).
Package versions are pinned in [`requirements.txt`](../requirements.txt).

## 1. Data

**Source.** GEO series [GSE161731](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161731)
(McClain *et al.*, "Dysregulated transcriptional responses to SARS-CoV-2 in the
periphery", *Nature Communications* 12:1079, 2021,
[doi:10.1038/s41467-021-21289-y](https://doi.org/10.1038/s41467-021-21289-y)). This is bulk RNA-seq of peripheral whole
blood from patients with COVID-19, seasonal coronavirus infection, influenza or
bacterial pneumonia, and from healthy controls.

**Files used** (GEO supplementary FTP):

| File | Content |
|---|---|
| `GSE161731_counts.csv.gz` | raw gene-level read counts, 60,675 Ensembl genes x 201 libraries |
| `GSE161731_counts_key.csv.gz` | per-library metadata: `rna_id`, `subject_id`, `age`, `gender`, `race`, `cohort`, `time_since_onset`, `hospitalized`, `batch` |

The group labels were read from the `cohort` column and were not assumed in
advance. The labels present are `COVID-19`, `CoV other`, `Influenza`, `Bacterial`
and `healthy`. This project analyses `Influenza`, `Bacterial` and `healthy`, which
are relabelled `Healthy` for display. None of these subjects has repeated samples.
The 3 count columns that have no metadata row are ignored.

**Gene annotation.** Ensembl gene IDs were mapped to approved symbols using the
HGNC complete set (downloaded at run time). IDs with no HGNC match keep their
Ensembl ID as their label. They are still tested, but they are excluded from the
enrichment background and from display tables.

## 2. Quality control (`src/qc.py`)

Per-sample metrics:
- library size (total assigned reads)
- detected genes (count > 0)
- % reads from globin genes (HBA1/2, HBB, HBD, HBG1/2, ...)
- % reads from mitochondrial (MT-) genes

**Exclusion rule.** A sample was excluded if it had fewer than 15 M reads or
fewer than 10,000 detected genes. One bacterial sample was excluded: `94478`,
with 9.4 M reads and 5,332 detected genes (median about 19,400).

**Deviation from the initial plan (stated for transparency).** The first rule
specified was "more than 3 MADs below the median" on log10 library size or on
detected genes. Library sizes in this dataset are tightly distributed, so that rule
also flagged four healthy controls with 27–33 M reads. These four samples are
adequate for RNA-seq and sit inside the healthy cluster in PCA. Removing them would
have discarded 21% of the controls without a technical reason. The MAD flags are
still computed and reported in `results/tables/qc_metrics.csv`, but they are not
used for exclusion.

**Exploration.** Genes were pre-filtered: a gene was kept if it had at least 10
reads in at least as many samples as the smallest group. The remaining genes were
transformed with a blind variance-stabilising transform (PyDESeq2 `vst`,
`use_design=False`). PCA used the 500 most variable genes. The sample–sample
correlation heatmap uses Pearson correlation on the same genes, with
average-linkage clustering.

## 3. Differential expression (`src/differential_expression.py`)

- **Tool.** PyDESeq2 0.7 (Python implementation of DESeq2): median-of-ratios size
  factors, parametric dispersion trend with empirical-Bayes shrinkage of
  dispersions, a negative-binomial GLM, and Wald tests. Cook's-distance outliers
  were refit, and independent filtering was on.
- **Design.** `~ batch + sex + group`. Sequencing batch (2 levels) and sex are
  nuisance covariates.
- **Contrasts.** Influenza vs Healthy, Bacterial vs Healthy, Influenza vs Bacterial.
  A positive log2FC means higher in the first-named group.
- **DEG definition.** BH-adjusted p < 0.05 and |log2FC| > 1. Fold changes are
  maximum-likelihood estimates; no LFC shrinkage was applied.
- **Age sensitivity analysis.** The bacterial cohort is much older than the others
  (median age 64 vs 18). Influenza vs Bacterial was therefore re-fit on those 40
  samples with standardised age added as a covariate
  (`~ batch + sex + age_z + group`). Age and group overlap only partly (influenza
  0–51 years, bacterial 33–87 years), so this model is weakly identified. It is
  used only to gauge how much of the signal could be driven by age; the report
  gives the retention rate and the fold-change concordance.
- **Healthy-only comparisons are not age-adjustable.** Healthy controls are 18–20
  years old, so age cannot be adjusted for in the two "vs Healthy" contrasts.

## 4. Enrichment (`src/enrichment.py`)

- **Gene-set libraries.** Enrichr libraries KEGG_2021_Human, Reactome_2022 and
  GO_Biological_Process_2023, fetched with `gseapy.get_library` and cached.
- **Test.** Over-representation analysis (hypergeometric test, `gseapy.enrich`),
  run separately on the DEGs up and down in each contrast.
- **Background.** All tested genes that have an HGNC symbol, not the whole genome.
  Gene sets were restricted to this background and kept if they contained 10–500
  genes. P-values were BH-adjusted within each library × gene-list combination.
- **Interferon score.** For each sample, the mean of row-z-scored VST expression
  over the expressed genes in Reactome *Interferon Alpha/Beta Signaling*. This gene
  set is an *a priori* definition, not selected from these data. Groups were
  compared with two-sided Mann–Whitney U tests, Bonferroni-corrected for 3
  comparisons.

## 5. Classifier (`src/classifier.py`)

**Task.** Influenza (positive class) vs bacterial pneumonia, using the 40 samples
that passed QC (17 vs 23).

**Leakage control.** The input is raw counts. Every data-dependent transformation
is a step inside a scikit-learn `Pipeline`, so it is fit on training data only:

1. per-sample log2(CPM + 1). This is stateless and uses no information from other
   samples.
2. an expression filter: keep genes with log2CPM > 1 in at least 30% of the
   *training* samples.
3. `SelectKBest(f_classif, k)`: univariate selection on the training fold.
4. `StandardScaler`.
5. the model:
   - L2 logistic regression (`class_weight="balanced"`), grid k ∈ {10, 50, 200,
     1000}, C ∈ {0.01, 0.1, 1, 10}.
   - random forest (300 trees, balanced), grid k ∈ {50, 200, 1000},
     max_features ∈ {sqrt, 0.3}.

The differential expression results, which were computed on all samples, are
never used to choose features. They are joined to the gene tables only afterwards,
for interpretation.

**Evaluation.**

1. *Hold-out.* Stratified 70/30 split (`random_state=42`), giving 28 training and
   12 test samples. Hyper-parameters were tuned by inner 4-fold stratified CV on
   the training set. The test set was scored once, and the report gives AUC,
   confusion matrix, sensitivity and specificity. A bootstrap AUC CI was computed,
   but it collapses to 1–1 when separation is perfect. An exact Clopper–Pearson
   95% CI on accuracy is reported instead.
2. *Nested repeated CV.* Outer stratified 5-fold × 10 repeats, with the inner
   4-fold grid search re-run inside every outer training fold. Two AUC summaries
   are reported: the AUC of the pooled out-of-fold predictions in each repeat
   (mean ± SD over the 10 repeats), and the mean ± SD of the 50 per-fold AUCs.
3. *Permutation test.* `permutation_test_score` with 200 label permutations, using
   a fixed pipeline (k = 50, C = 1) and 5-fold CV.
4. *Baselines under the same nested CV.* Age only, and age + sex (logistic
   regression). As an untrained reference, the AUC of the a-priori interferon
   score.
5. *Interpretation.*
   - Selection frequency of each gene across the 50 outer-fold fits.
   - Coefficients of the logistic regression refit on all samples.
   - Random-forest impurity importances.
   - For each final-model gene, the Spearman correlation with age *within the
     bacterial group* (ages 33–87), as a check for age-tracking genes.

## 6. Extension: infected nasal epithelium (`src/nasal_epithelium.py`)

- **Data.** GEO [GSE137747](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137747)
  (Tan *et al.*, *Cells* 2019, [doi:10.3390/cells8090986](https://doi.org/10.3390/cells8090986)):
  in-vitro differentiated human nasal epithelial cells infected with H3N2 influenza.
  Inputs are the featureCounts gene counts (`GSE137747_genecounts_final.txt.gz`) and
  the series-matrix metadata (donor, time point). Count columns, named by BAM file,
  are matched to samples through the `RHP` library IDs.
- **Metadata conflict.** For donors S19-1, S02-1 and 33-3, the third sample's GEO
  *title* says 48 h but its *characteristics* field says 24 h. The correct label
  could not be determined, so these 3 samples were excluded. This leaves 0 h and
  8 h for all 10 donors, and 24 h and 48 h for 7 donors. The published study
  reports 7 donors.
- **Model.** PyDESeq2 `~ donor + time`, a paired design with 0 h as reference.
  Contrasts are 8 h, 24 h and 48 h vs 0 h. The DEG thresholds are the same as for
  the blood data.
- **Cross-tissue comparison** with blood Influenza vs Healthy, restricted to genes
  tested in both datasets:
  - overlap of up-regulated DEGs, with a hypergeometric test;
  - Spearman correlation of log2FC across all common genes and across the
    Reactome IFN-α/β genes.
- **Nasal IFN-α/β score.** Built the same way as the blood score. Each time point is
  compared with 0 h by a paired Wilcoxon signed-rank test, matched by donor.
- **Pathway analysis.** Over-representation analysis of nasal up-regulated genes
  (Reactome, GO BP), using the same procedure as for the blood data.

## 7. Figures and report

- `src/figures.py` writes 300-dpi PNG and vector PDF files to `results/figures/`.
- `src/report.py` writes `results/REPORT.md` and `results/tables/key_numbers.json`,
  reading every number from the result tables.
- The notebook `notebooks/01_results_walkthrough.ipynb` loads the same tables and
  figures.

## 8. Reproducibility

- Python 3.12, with versions pinned in `requirements.txt`.
- Random seeds are fixed (`RANDOM_STATE = 42`).
- A `Dockerfile` is provided.
- Raw data are downloaded at run time and are not stored in the repository.
