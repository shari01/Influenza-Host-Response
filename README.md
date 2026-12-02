# Influenza Host Response: whole-blood transcriptomics of influenza vs bacterial pneumonia

![Python](https://img.shields.io/badge/python-3.12-blue)
![PyDESeq2](https://img.shields.io/badge/DE-PyDESeq2%200.7-informative)
![Data](https://img.shields.io/badge/data-GEO%20GSE161731-lightgrey)

This repository re-analyses public bulk RNA-seq of **peripheral whole blood** from
patients with **influenza**, patients with **bacterial pneumonia**, and **healthy
controls** (GEO [GSE161731](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161731)).
The pipeline covers QC, differential expression with PyDESeq2, KEGG/Reactome/GO
enrichment, and a leakage-controlled machine-learning classifier. The results show
three things:

- Influenza produces a blood signature dominated by **type-I interferon**.
- Bacterial pneumonia produces a **neutrophil-degranulation / inflammatory** signature.
- A small set of interferon-stimulated genes separates the two infections in this
  cohort.

An optional extension compares the blood signature with influenza-infected **nasal
epithelium**
([GSE137747](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137747)).
The whole analysis runs with a single command, and every number below is produced
by the scripts in `src/`.

> **Full results with gene tables:** [`results/REPORT.md`](results/REPORT.md) ·
> **PDF report:** [`results/REPORT.pdf`](results/REPORT.pdf) ·
> **Walkthrough notebook:** [`notebooks/01_results_walkthrough.ipynb`](notebooks/01_results_walkthrough.ipynb) ·
> **Methods:** [`docs/methods.md`](docs/methods.md)

---

## Key findings

| | |
|---|---|
| **Influenza vs Healthy** | 1,336 DEGs. The genes higher in influenza are dominated by interferon / antiviral defence, e.g. *Defense response to virus* (FDR 1.8e-35) and *Interferon alpha/beta signaling* (32 of 58 genes, FDR 1.9e-28). Top genes: IRF7, IFI27, SPATS2L, PLSCR1. |
| **Bacterial vs Healthy** | 6,011 DEGs. The genes higher in bacterial pneumonia are dominated by *Neutrophil degranulation* (177 genes, FDR 9.0e-41) and inflammatory / interleukin signalling. Top genes: GADD45A, PFKFB3, GAS7, IL18R1, IRAK3. |
| **Influenza vs Bacterial** | 3,910 DEGs. Interferon and antiviral genes (USP18, HERC6, OAS1/2, ISG15) are higher in influenza; neutrophil and IL-1 pathway genes (IL1R2, IRAK3, ARG1, PFKFB2) are higher in bacterial pneumonia. |
| **Interferon score** | A pre-defined IFN-α/β gene-set score is higher in influenza than in healthy controls and than in bacterial pneumonia (Bonferroni p = 3.7e-6 and 5.8e-6). It does not differ between bacterial pneumonia and healthy controls (p = 0.59). |
| **Classifier** | Influenza vs bacterial pneumonia: nested-CV ROC-AUC **1.00 ± 0.00** for both logistic regression and random forest (permutation p = 0.005). Caveat: an **age-only baseline reaches AUC 0.945**, because the cohorts differ strongly in age (see Limitations). At a fixed threshold, the expression models are clearly better than age (balanced accuracy 0.98 vs 0.81). |
| **Nasal epithelium** | 208 of 523 genes induced at 24 h in infected nasal epithelium are also up in influenza blood (18.8 expected by chance; hypergeometric p = 1.5e-173). IFN-α/β genes change concordantly in the two tissues (Spearman ρ = 0.79). |

---

## Biological background

Telling **viral from bacterial** respiratory infection is one of the most common
decisions in acute care, and one of the hardest. Symptoms, imaging and routine labs
overlap. Cultures are slow and often negative. Because of this uncertainty, many
patients with viral illness receive antibiotics they do not need, which drives
antimicrobial resistance, while some bacterial infections are treated late.

The **host response** offers an alternative to detecting the pathogen directly.
Circulating leukocytes respond to the type of pathogen with distinct transcriptional
programmes:

* **Viruses** such as influenza are sensed by pattern-recognition receptors
  (RIG-I/MDA5, TLR7). These trigger **type-I interferon** (IFN-α/β) production.
  Through JAK-STAT signalling, interferon induces hundreds of
  **interferon-stimulated genes** (ISGs) such as *IFI27*, *IFI44L*, *RSAD2*, *ISG15*,
  *OAS1-3*, *MX1* and *SIGLEC1*. These are expressed strongly in blood monocytes and
  neutrophils.
* **Bacteria** activate TLR2/TLR4 and inflammasome pathways. This leads to
  emergency granulopoiesis, **neutrophil activation and degranulation**,
  IL-1-family signalling and metabolic reprogramming (glycolysis), and often
  relative lymphopenia.

Whole blood is easy to sample and reflects these systemic responses, so the host
response is being developed into rapid **triage tests**. These include blood mRNA
signatures built from ISG and neutrophil genes, and host-protein assays such as
FebriDx (MxA + CRP) and MeMed BV (TRAIL, IP-10, CRP). They aim to support antibiotic
stewardship and earlier, correct treatment. This project explores that biology in a public cohort.

---

## Data

| | |
|---|---|
| **Primary** | GEO **[GSE161731](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161731)**: whole-blood bulk RNA-seq. McClain *et al.*, *Nat Commun* 12:1079 (2021), [doi:10.1038/s41467-021-21289-y](https://doi.org/10.1038/s41467-021-21289-y) |
| Files | `GSE161731_counts.csv.gz` (raw counts, 60,675 genes) and `GSE161731_counts_key.csv.gz` (metadata), from the GEO supplementary FTP |
| Groups in GEO (`cohort`) | COVID-19 (77 samples), CoV other (61), Bacterial (24), healthy (19), Influenza (17) |
| Analysed | Influenza 17, Bacterial 23, Healthy 19. One bacterial library failed QC (9.4 M reads, 5,332 detected genes) |
| **Extension** | GEO **[GSE137747](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137747)**: H3N2-infected human nasal epithelial cells, 0/8/24/48 h. Tan *et al.*, *Cells* 8:986 (2019), [doi:10.3390/cells8090986](https://doi.org/10.3390/cells8090986) |

The group labels were read directly from the GEO metadata, not assumed. Raw data are
downloaded at run time and are not stored in the repository.

---

## Methods summary

| Step | Script | What it does |
|---|---|---|
| 1 | [`data_download.py`](src/data_download.py) | Fetch counts + metadata from GEO (cached), map Ensembl IDs to HGNC symbols, print the real cohort labels |
| 2 | [`qc.py`](src/qc.py) | Library size, detected genes, % globin / mitochondrial reads; PCA and correlation heatmap on VST data; exclusion by absolute floors (< 15 M reads or < 10k genes) |
| 3 | [`differential_expression.py`](src/differential_expression.py) | PyDESeq2 `~ batch + sex + group`, Wald tests for 3 contrasts, DEG = padj < 0.05 and \|log2FC\| > 1; age-adjusted sensitivity re-fit |
| 4 | [`enrichment.py`](src/enrichment.py) | Over-representation tests (gseapy) for up- and down-regulated DEGs against KEGG 2021, Reactome 2022 and GO BP 2023, using the **tested genes as background**; per-sample IFN-α/β score |
| 5 | [`classifier.py`](src/classifier.py) | Logistic regression + random forest, Influenza vs Bacterial. All feature processing happens **inside** CV folds. Hold-out test, nested repeated CV, permutation test, age baselines |
| 6 | [`nasal_epithelium.py`](src/nasal_epithelium.py) | Optional GSE137747 extension: paired `~ donor + time` DE and cross-tissue comparison |
| 7 | [`figures.py`](src/figures.py) / [`report.py`](src/report.py) / [`report_pdf.py`](src/report_pdf.py) | 300-dpi PNG + PDF figures; `results/REPORT.md` and `results/REPORT.pdf`, generated from the tables |

Full details are in [`docs/methods.md`](docs/methods.md).

---

## Results

### 1. Global structure: three distinct blood states

<img src="results/figures/fig1_pca.png" width="480" alt="PCA">

PC1 (49% of variance) separates **bacterial pneumonia** from the other groups. PC2
(16%) separates **influenza** from healthy controls. Sequencing batch and sex do not
drive the main axes (see [QC figures](results/figures/qc/)).

### 2. Differential expression

| Contrast | DEGs | Higher in 1st group | Higher in 2nd group |
|---|---:|---:|---:|
| Influenza vs Healthy | 1,336 | 701 | 635 |
| Bacterial vs Healthy | 6,011 | 2,749 | 3,262 |
| Influenza vs Bacterial | 3,910 | 1,873 | 2,037 |

19,609 genes were tested; DEG = padj < 0.05 and |log2FC| > 1. Of the 1,336 influenza
DEGs, 896 are shared with the bacterial response: these form a common "acute
infection" component. Bacterial pneumonia perturbs blood far more widely than
influenza.

![Volcano plots](results/figures/fig2_volcano_all_contrasts.png)

**Top 50 DEGs, Influenza vs Bacterial.** Two blocks are visible. An ISG block (IRF7,
MX1, OAS1/2, ISG15, USP18, HERC6) is high in influenza. A neutrophil / IL-1 block
(IL1R2, IRAK3, ARG1, IL18R1, GADD45A, PFKFB2) is high in bacterial pneumonia.
Healthy controls sit low on both.

<img src="results/figures/fig3_heatmap_top50_Influenza_vs_Bacterial.png" width="640" alt="Heatmap">

Heatmaps for the other contrasts:
[Influenza vs Healthy](results/figures/fig3_heatmap_top50_Influenza_vs_Healthy.png) ·
[Bacterial vs Healthy](results/figures/fig3_heatmap_top50_Bacterial_vs_Healthy.png).
Gene tables are in [`results/REPORT.md`](results/REPORT.md#3-top-genes-per-contrast).

### 3. Pathways: interferon in influenza, neutrophils in bacterial pneumonia

<img src="results/figures/fig4_enrichment_Influenza_vs_Healthy.png" width="49%" alt="Enrichment flu vs healthy"> <img src="results/figures/fig4_enrichment_Influenza_vs_Bacterial.png" width="49%" alt="Enrichment flu vs bacterial">

* **Interferon signalling dominates the influenza response.** All ten most
  significant terms among genes higher in influenza (vs healthy) are interferon,
  antiviral-defence or cytokine-response terms. Examples: *Defense response to virus*
  (56 genes, FDR 1.8e-35), *Interferon signaling* (FDR 1.5e-30), *Interferon
  alpha/beta signaling* (32 of 58 genes, FDR 1.9e-28), and *Interferon gamma
  signaling* (FDR 2.1e-17).
* **Genes lower in influenza are mostly ribosomal-protein and translation genes**
  (RPL/RPS). Reactome terms such as "Viral mRNA translation" and "Selenocysteine
  synthesis" are made up of these same ribosomal genes; they do not indicate an
  antiviral process. The pattern is consistent with changes in leukocyte composition,
  such as lower lymphocyte proportions, but this was not measured directly.
* **The bacterial response is a neutrophil and inflammatory programme.** Top terms
  are *Neutrophil degranulation* (177 genes, FDR 9.0e-41), *Hemostasis*,
  *Inflammatory response* and *Signaling by interleukins*. Glycolytic regulators
  (PFKFB2/3) and negative regulators of TLR signalling (IRAK3, IL1R2) are among the
  strongest genes.
* **Influenza vs bacterial (head to head).** Genes higher in bacterial pneumonia are
  enriched for *Neutrophil degranulation* (FDR 6.4e-24). Genes higher in influenza
  are enriched for *Defense response to virus* (FDR 1.1e-12), *T cell activation*
  and *Antigen processing and presentation* (HLA genes).

[Bacterial vs Healthy dotplot](results/figures/fig4_enrichment_Bacterial_vs_Healthy.png) ·
[full enrichment tables](results/tables/)

### 4. A pre-defined interferon score separates influenza

<img src="results/figures/fig7_interferon_score.png" width="380" alt="IFN score">

The score is the mean z-scored expression of the 58 expressed Reactome IFN-α/β genes.
This gene set is defined in advance, not selected from these data. Group medians:
Influenza 0.64, Bacterial −0.29, Healthy −0.40. Influenza differs from both other
groups (Bonferroni-adjusted p = 3.7e-6 vs Healthy, 5.8e-6 vs Bacterial).
Bacterial pneumonia does not differ from healthy controls (p = 0.59). Used alone and
without any training, the score separates influenza from bacterial pneumonia with
AUC 0.946.

### 5. Classifier: influenza vs bacterial pneumonia

![ROC](results/figures/fig5_classifier_roc.png)

| Evaluation | Logistic regression | Random forest |
|---|---|---|
| Nested CV (5-fold × 10 repeats), ROC-AUC | **1.00 ± 0.00** | **1.00 ± 0.00** |
| Nested CV balanced accuracy (threshold 0.5) | 0.980 (sens. 1.000, spec. 0.961) | 0.985 (sens. 1.000, spec. 0.970) |
| Held-out test set (n = 12, scored once) | 12/12 correct, AUC 1.00 | 12/12 correct, AUC 1.00 |
| Exact 95% CI on hold-out accuracy | 74–100% | 74–100% |
| Label-permutation test (200 perms) | p = 0.005 (smallest attainable) | |
| *Baseline: age only (nested CV)* | *AUC 0.945 ± 0.005; balanced accuracy 0.811* | |
| *Baseline: age + sex (nested CV)* | *AUC 0.912 ± 0.040; balanced accuracy 0.806* | |
| *Reference: IFN-α/β score, no training* | *AUC 0.946* | |

**How leakage was prevented:**
- Features start from raw counts.
- log-CPM, the expression filter, univariate gene selection (`SelectKBest`) and
  scaling all run inside a scikit-learn `Pipeline`, so they are refit on each
  training fold.
- Hyper-parameters are tuned by an inner CV loop.
- The DE results (which used all samples) are **never** used to choose features.

**Genes that separate the groups.** The genes chosen most consistently across the
50 outer-fold fits are ISGs: USP18, HERC6 and SIGLEC1 (selected in 100% of folds)
and OAS2 (98%). All are higher in influenza. GAS7 is the leading gene higher in
bacterial pneumonia. The full list, with coefficients,
selection frequency and an age check, is in
[`results/REPORT.md`](results/REPORT.md#8-classifier-genes).

<img src="results/figures/fig8_classifier_genes.png" alt="Classifier genes">

**Honest reading.** Perfect separation reflects how different viral and bacterial
host responses are. But it is also helped by this cohort's structure: an age-only
model already reaches AUC 0.945. Two observations support a biological signal
rather than an age artefact:
- At a fixed threshold the expression models are clearly better than age: balanced
  accuracy 0.98 vs 0.81.
- The top classifier genes are canonical ISGs. None of the 10 final-model genes is
  associated with age within the bacterial group (all p > 0.1; see report).

For comparison, the untrained IFN-α/β score alone reaches AUC 0.946. Still, only an age-matched,
independent cohort can show how well the model generalises.

### 6. Extension: does the nasal epithelium show the same signature?

<img src="results/figures/fig10_blood_vs_nasal_lfc.png" alt="Blood vs nasal">

In influenza-infected nasal epithelial cultures (GSE137747; paired by donor), the
response builds over time: 101 DEGs at 8 h, 884 at 24 h and 1,734 at 48 h (vs 0 h).
At every time point the top Reactome pathway is interferon signalling and the top GO
term is antiviral defence. At 24 h,
**208 of 523** up-regulated nasal genes are also up in influenza blood, against
18.8 expected by chance (p = 1.5e-173). The IFN-α/β genes change concordantly in the
two tissues (Spearman ρ = 0.79). The type-I interferon programme that marks
influenza in blood is therefore also induced at the site of infection, while the
rest of the two transcriptomes correlates only weakly (ρ = 0.23 across all genes).
[Nasal IFN time course](results/figures/fig9_nasal_ifn_timecourse.png).

---

## Limitations

* **Single cohort, not externally validated.** All blood results come from one study
  (GSE161731), with 17 influenza, 23 bacterial and 19 healthy samples analysed. No
  independent cohort was used to test the DEGs or the classifier.
* **The classifier is a demonstration, not a clinical tool.** It is not calibrated,
  and its threshold was not chosen for a clinical use case. With n = 40 its
  performance estimates are imprecise: the hold-out accuracy 95% CI is 74–100%. It
  would need prospective validation in undifferentiated patients, where viral and
  bacterial infections co-occur and mimic each other.
* **Age confounding.** Bacterial pneumonia patients are much older (median 64 years)
  than influenza patients (18) or healthy controls (18). Healthy controls are all
  18–20 years old, so age cannot be adjusted for in the "vs Healthy" contrasts.
  For Influenza vs Bacterial, an age-adjusted re-fit keeps 62% of DEGs, with a
  fold-change correlation of ρ = 0.93. Age alone predicts group with AUC 0.945.
* **Other unmeasured confounders** may contribute: illness severity, time since
  symptom onset, hospitalisation, treatment such as antibiotics or steroids, and
  co-infection. Blood cell composition was not measured, so DE partly reflects shifts
  in cell proportions rather than per-cell regulation.
* **Enrichment uses over-representation tests**, which depend on the DEG thresholds.
  The gene-set libraries overlap, so related terms are not independent.
* **The nasal extension** is an in-vitro culture model with 7–10 donors. Three
  samples were excluded because their time labels conflict in GEO.

---

## Reproduce

```bash
git clone https://github.com/shari01/Influenza-Host-Response.git
cd Influenza-Host-Response
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_pipeline.py             # downloads data, runs everything (~20-25 min on 4 cores)
```

Options: `python run_pipeline.py --skip nasal` (blood analysis only),
`--from enrichment` (resume from a step), `--only figures report`.
Each step can also be run alone, e.g. `python src/qc.py`. Internet access is needed
for the GEO, HGNC and Enrichr downloads.

**Docker**

```bash
docker build -t influenza-host-response .
docker run --rm -v "$PWD/results:/app/results" -v "$PWD/data:/app/data" influenza-host-response
```

The pipeline was run end-to-end with Python 3.12 on Windows 10. The Dockerfile
(`python:3.12-slim`) is provided for convenience but was not built in that
environment. Package versions are pinned in [`requirements.txt`](requirements.txt)
and random seeds are fixed.

## Repository structure

```
Influenza-Host-Response/
├── README.md
├── run_pipeline.py          # single entry point
├── requirements.txt
├── Dockerfile
├── src/                     # one module per pipeline step (+ config, plotting helpers)
├── notebooks/               # results walkthrough notebook (executed)
├── results/
│   ├── REPORT.md            # auto-generated report with all gene tables
│   ├── REPORT.pdf           # the same results as an 18-page PDF
│   ├── tables/              # DE results, DEG lists, enrichment, classifier metrics, signatures
│   └── figures/             # PNG (300 dpi) + PDF; qc/ subfolder
├── docs/methods.md
└── data/                    # gitignored; filled by the pipeline
```

## Acknowledgements and data credit

The data were generated by McClain *et al.* (GSE161731) and Tan *et al.*
(GSE137747), and are used here under GEO's public-data terms. Gene annotation comes
from HGNC; gene sets come from Enrichr (KEGG, Reactome, GO).

---

*This is a self-initiated learning project. It is not affiliated with the original
studies and is not intended for clinical use.*
