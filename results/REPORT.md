# Results report: host whole-blood response to influenza vs bacterial pneumonia

Dataset: **GSE161731** ([GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161731)). Generated automatically by `src/report.py` on 2026-12-02; every number below is read from `results/tables/`.

## Contents

1. [Cohort and QC](#1-cohort-and-qc)
2. [Differential expression](#2-differential-expression)
3. [Top genes per contrast](#3-top-genes-per-contrast)
4. [Gene signatures](#4-gene-signatures)
5. [Pathway enrichment](#5-pathway-enrichment)
6. [Interferon signature](#6-interferon-signature)
7. [Classifier](#7-classifier)
8. [Classifier genes](#8-classifier-genes)
9. [Extension: infected nasal epithelium (GSE137747)](#9-extension-infected-nasal-epithelium-gse137747)

## 1. Cohort and QC

Cohort labels exactly as they appear in the GEO metadata (`cohort` column):

| GEO cohort   |   Samples |   Subjects |
|:-------------|----------:|-----------:|
| COVID-19     |        77 |         46 |
| CoV other    |        61 |         51 |
| Bacterial    |        24 |         24 |
| healthy      |        19 |         19 |
| Influenza    |        17 |         17 |

Groups analysed here (before QC):

| group     |   n |   Age median | Age IQR   | Age range   |   Female n |   Female % |   Batch 1 |   Batch 2 |
|:----------|----:|-------------:|:----------|:------------|-----------:|-----------:|----------:|----------:|
| Healthy   |  19 |           18 | 18-19     | 18-20       |          8 |       42.1 |        18 |         1 |
| Influenza |  17 |           18 | 16-21     | 0-51        |          8 |       47.1 |        14 |         3 |
| Bacterial |  24 |           64 | 48-77     | 33-87       |         14 |       58.3 |        22 |         2 |

**Age is confounded with group**: the bacterial pneumonia cohort is much older than the influenza and healthy cohorts. See the age sensitivity analysis (section 2) and age-only classifier baseline (section 7).

QC exclusions (< 15M reads or < 10,000 detected genes): `94478` (Bacterial, 9.4M reads, 5,332 genes). **59 samples** were analysed.

![QC metrics](figures/qc/qc_sample_metrics.png)

![PCA](figures/fig1_pca.png)

## 2. Differential expression

PyDESeq2, design `~ batch + sex + group`; DEG = padj < 0.05 and |log2FC| > 1. `up` = higher in the first-named group.

| contrast               |   genes_tested |   padj_lt_0.05 |   DEGs_total |   DEGs_up (higher in numerator) |   DEGs_down (higher in denominator) |
|:-----------------------|---------------:|---------------:|-------------:|--------------------------------:|------------------------------------:|
| Influenza vs Healthy   |          19609 |           2929 |         1336 |                             701 |                                 635 |
| Bacterial vs Healthy   |          19609 |          10345 |         6011 |                            2749 |                                3262 |
| Influenza vs Bacterial |          19609 |           8023 |         3910 |                            1873 |                                2037 |

Overlap of DEG sets:

| set                       |    n |
|:--------------------------|-----:|
| Influenza_vs_Healthy only |  440 |
| Bacterial_vs_Healthy only | 5115 |
| Shared (both vs Healthy)  |  896 |
| Influenza_vs_Bacterial    | 3910 |

**Age sensitivity (Influenza vs Bacterial re-fit with age as covariate):** 2,890 DEGs (vs 3,910 in the main model); 2,421 (61.9%) of the main DEGs remain significant with the same sign; Spearman correlation of log2FC across main DEGs = 0.93.

![Volcano plots](figures/fig2_volcano_all_contrasts.png)

## 3. Top genes per contrast

Top 20 DEGs in each direction ranked by adjusted p-value (genes without an HGNC symbol omitted from these display tables; full tables in `results/tables/DE_*_full.csv`).

### Influenza vs Healthy

**Higher in Influenza**

| Gene    | Description                                   |   log2FC |    padj |   baseMean |
|:--------|:----------------------------------------------|---------:|--------:|-----------:|
| IRF7    | interferon regulatory factor 7                |     3.02 | 2.5e-22 |      25502 |
| IFI27   | interferon alpha inducible protein 27         |     6.13 | 8.8e-20 |       8666 |
| SPATS2L | spermatogenesis associated serine rich 2 like |     4.42 | 2.4e-19 |       3305 |
| PLSCR1  | phospholipid scramblase 1                     |     3.01 | 3.3e-19 |       9771 |
| TOR1B   | torsin family 1 member B                      |     2.28 | 3.4e-19 |       3724 |
| TCN2    | transcobalamin 2                              |     2.84 | 8.1e-18 |       1835 |
| IL1RN   | interleukin 1 receptor antagonist             |     3    | 2.4e-17 |      19147 |
| CDKN1A  | cyclin dependent kinase inhibitor 1A          |     2.1  | 2.4e-17 |       2480 |
| TRIM5   | tripartite motif containing 5                 |     2.05 | 7.2e-17 |       2864 |
| FBXO6   | F-box protein 6                               |     2.45 | 1.1e-16 |       2916 |
| CNP     | 2',3'-cyclic nucleotide 3' phosphodiesterase  |     1.6  | 1.1e-16 |       5134 |
| RUBCN   | rubicon autophagy regulator                   |     1.66 | 2.8e-16 |       5019 |
| OAS1    | 2'-5'-oligoadenylate synthetase 1             |     3.22 | 3.7e-16 |      24461 |
| TRIM26  | tripartite motif containing 26                |     1.11 | 6.4e-16 |       4868 |
| PML     | PML nuclear body scaffold                     |     2.41 | 8.1e-16 |      16810 |
| TMEM140 | transmembrane protein 140                     |     2.32 | 1.2e-15 |      12707 |
| ZBP1    | Z-DNA binding protein 1                       |     2.67 | 1.9e-15 |      11418 |
| OAS2    | 2'-5'-oligoadenylate synthetase 2             |     3.12 | 2e-15   |      24943 |
| CSRNP1  | cysteine and serine rich nuclear protein 1    |     2.25 | 2.6e-15 |       5536 |
| TRIM14  | tripartite motif containing 14                |     1.46 | 2.7e-15 |       6403 |

**Higher in Healthy**

| Gene     | Description                                      |   log2FC |    padj |   baseMean |
|:---------|:-------------------------------------------------|---------:|--------:|-----------:|
| RPL6     | ribosomal protein L6                             |    -1.84 | 1.9e-20 |      14165 |
| RPS6     | ribosomal protein S6                             |    -1.91 | 1.2e-18 |      27563 |
| RPL4     | ribosomal protein L4                             |    -1.83 | 2e-18   |      33434 |
| RPS27A   | ribosomal protein S27a                           |    -2.3  | 1.3e-17 |      11461 |
| RPL3     | ribosomal protein L3                             |    -1.99 | 2.5e-17 |      44771 |
| EEF1A1   | eukaryotic translation elongation factor 1 alpha |    -1.77 | 2.1e-16 |     144960 |
| RPS14    | ribosomal protein S14                            |    -1.91 | 2.9e-16 |      12679 |
| RPS23    | ribosomal protein S23                            |    -2.25 | 5.3e-16 |      11604 |
| RPS20    | ribosomal protein S20                            |    -2.07 | 9e-16   |      15795 |
| EEF1B2   | eukaryotic translation elongation factor 1 beta  |    -2.21 | 2.4e-15 |       4336 |
| RPL5     | ribosomal protein L5                             |    -1.76 | 5.1e-15 |      12764 |
| RPS18    | ribosomal protein S18                            |    -2.14 | 6.5e-15 |      16652 |
| RPL22    | ribosomal protein L22                            |    -1.93 | 9.1e-15 |       6501 |
| RPS8     | ribosomal protein S8                             |    -1.54 | 1.3e-14 |      16137 |
| RPL13AP5 | ribosomal protein L13a pseudogene 5              |    -1.86 | 1.7e-14 |        971 |
| SNHG29   | small nucleolar RNA host gene 29                 |    -1.74 | 3.3e-14 |       3774 |
| EIF4B    | eukaryotic translation initiation factor 4B      |    -1.07 | 5.5e-14 |      16364 |
| RPS5     | ribosomal protein S5                             |    -1.87 | 5.5e-14 |      11095 |
| RPL27A   | ribosomal protein L27a                           |    -1.48 | 5.7e-14 |      25417 |
| RPS3     | ribosomal protein S3                             |    -1.54 | 6.6e-14 |      33219 |

![Heatmap Influenza_vs_Healthy](figures/fig3_heatmap_top50_Influenza_vs_Healthy.png)

### Bacterial vs Healthy

**Higher in Bacterial**

| Gene    | Description                                      |   log2FC |    padj |   baseMean |
|:--------|:-------------------------------------------------|---------:|--------:|-----------:|
| GADD45A | growth arrest and DNA damage inducible alpha     |     4.78 | 1.4e-70 |       2942 |
| PFKFB3  | 6-phosphofructo-2-kinase/fructose-2,6-biphosphat |     4.71 | 1.6e-66 |      23542 |
| GAS7    | growth arrest specific 7                         |     3    | 2.6e-66 |      20054 |
| GYG1    | glycogenin 1                                     |     4.16 | 6.9e-63 |      12426 |
| PFKFB2  | 6-phosphofructo-2-kinase/fructose-2,6-biphosphat |     5.69 | 1.4e-62 |       7633 |
| IL18R1  | interleukin 18 receptor 1                        |     4.88 | 4e-59   |       6540 |
| IRAK3   | interleukin 1 receptor associated kinase 3       |     3.8  | 1.8e-57 |      15168 |
| MAPK14  | mitogen-activated protein kinase 14              |     3.28 | 2e-55   |      21474 |
| SLC2A3  | solute carrier family 2 member 3                 |     3.24 | 3.4e-52 |      41606 |
| STOM    | stomatin                                         |     3.54 | 3.1e-51 |      15671 |
| ATP9A   | ATPase phospholipid transporting 9A              |     4.66 | 8.9e-51 |       2098 |
| ETS2    | ETS proto-oncogene 2, transcription factor       |     2.88 | 1e-50   |       7460 |
| FKBP5   | FKBP prolyl isomerase 5                          |     3.76 | 1.1e-50 |      26800 |
| AGFG1   | ArfGAP with FG repeats 1                         |     3.15 | 1.8e-49 |       8019 |
| MKNK1   | MAPK interacting serine/threonine kinase 1       |     2.87 | 2.8e-49 |      15264 |
| ACVR1B  | activin A receptor type 1B                       |     2.57 | 8e-48   |       2888 |
| NLRC4   | NLR family CARD domain containing 4              |     2.88 | 1e-47   |       5080 |
| SLC9D1  | solute carrier family 9 member D1                |     2.56 | 1.8e-47 |       2876 |
| SAMSN1  | SAM domain, SH3 domain and nuclear localization  |     3.35 | 7.1e-46 |       3999 |
| MCEMP1  | mast cell expressed membrane protein 1           |     5.11 | 1.1e-45 |      10518 |

**Higher in Healthy**

| Gene     | Description                                     |   log2FC |    padj |   baseMean |
|:---------|:------------------------------------------------|---------:|--------:|-----------:|
| RPL6     | ribosomal protein L6                            |    -2.32 | 2e-41   |      14165 |
| RPS6     | ribosomal protein S6                            |    -2.47 | 1.2e-39 |      27563 |
| RPL27A   | ribosomal protein L27a                          |    -2.14 | 4.9e-36 |      25417 |
| RPS20    | ribosomal protein S20                           |    -2.72 | 8.4e-34 |      15795 |
| RPS18    | ribosomal protein S18                           |    -2.85 | 5.3e-33 |      16652 |
| RPS27A   | ribosomal protein S27a                          |    -2.78 | 1.9e-32 |      11461 |
| RPS14    | ribosomal protein S14                           |    -2.41 | 2.3e-32 |      12679 |
| RPL3     | ribosomal protein L3                            |    -2.4  | 1.5e-31 |      44771 |
| RPL13A   | ribosomal protein L13a                          |    -2.28 | 3.8e-31 |      52894 |
| RPL13AP5 | ribosomal protein L13a pseudogene 5             |    -2.44 | 4.9e-31 |        971 |
| RPL32    | ribosomal protein L32                           |    -2.4  | 6.1e-31 |      18521 |
| RPS8     | ribosomal protein S8                            |    -2.01 | 7.6e-31 |      16137 |
| EEF1B2   | eukaryotic translation elongation factor 1 beta |    -2.78 | 2.1e-30 |       4336 |
| RPL11    | ribosomal protein L11                           |    -2.81 | 2.2e-30 |      17685 |
| RPS25    | ribosomal protein S25                           |    -2.68 | 2.4e-30 |      12710 |
| RPL10A   | ribosomal protein L10a                          |    -1.95 | 2.7e-30 |      13530 |
| RPL4     | ribosomal protein L4                            |    -2.06 | 1.9e-29 |      33434 |
| RPL22    | ribosomal protein L22                           |    -2.41 | 6.5e-29 |       6501 |
| RPS13    | ribosomal protein S13                           |    -1.83 | 1e-28   |       6210 |
| RPL5     | ribosomal protein L5                            |    -2.17 | 1.3e-28 |      12764 |

![Heatmap Bacterial_vs_Healthy](figures/fig3_heatmap_top50_Bacterial_vs_Healthy.png)

### Influenza vs Bacterial

**Higher in Influenza**

| Gene     | Description                                      |   log2FC |    padj |   baseMean |
|:---------|:-------------------------------------------------|---------:|--------:|-----------:|
| HERC6    | HECT and RLD domain containing E3 ubiquitin prot |     3.88 | 2.6e-40 |       2401 |
| DHX58    | DExH-box helicase 58                             |     4    | 3.7e-39 |       5479 |
| USP18    | ubiquitin specific peptidase 18                  |     7.03 | 9.1e-37 |       2304 |
| OAS2     | 2'-5'-oligoadenylate synthetase 2                |     4.51 | 5.9e-36 |      24943 |
| SHFL     | shiftless antiviral inhibitor of ribosomal frame |     2.43 | 4.9e-35 |       6019 |
| ISG15    | ISG15 ubiquitin like modifier                    |     6.44 | 9.6e-34 |      34904 |
| KLHDC7B  | kelch domain containing 7B                       |     2.85 | 4.1e-33 |       1079 |
| PARP12   | poly(ADP-ribose) polymerase family member 12     |     3.1  | 1.9e-32 |       7497 |
| CNP      | 2',3'-cyclic nucleotide 3' phosphodiesterase     |     2.11 | 1.9e-32 |       5134 |
| LY6E     | lymphocyte antigen 6 family member E             |     4.72 | 1.1e-31 |      59037 |
| SSTR3    | somatostatin receptor 3                          |     2.77 | 1.2e-31 |        540 |
| OAS1     | 2'-5'-oligoadenylate synthetase 1                |     4.24 | 1.5e-31 |      24461 |
| MX1      | MX dynamin like GTPase 1                         |     4.95 | 2e-31   |      50773 |
| LGALS3BP | galectin 3 binding protein                       |     3.73 | 4.1e-31 |       5142 |
| IRF7     | interferon regulatory factor 7                   |     3.29 | 6.3e-31 |      25502 |
| APOBEC3F | apolipoprotein B mRNA editing enzyme catalytic s |     2.27 | 1.4e-30 |       1079 |
| ZBP1     | Z-DNA binding protein 1                          |     3.51 | 6.2e-30 |      11418 |
| SPATS2L  | spermatogenesis associated serine rich 2 like    |     5.07 | 2.4e-29 |       3305 |
| OASL     | 2'-5'-oligoadenylate synthetase like             |     4.35 | 3.3e-29 |      13508 |
| GALM     | galactose mutarotase                             |     3.44 | 6.8e-29 |       2214 |

**Higher in Bacterial**

| Gene    | Description                                      |   log2FC |    padj |   baseMean |
|:--------|:-------------------------------------------------|---------:|--------:|-----------:|
| ATP9A   | ATPase phospholipid transporting 9A              |    -5.03 | 9.3e-53 |       2098 |
| SLC9D1  | solute carrier family 9 member D1                |    -2.79 | 1.6e-50 |       2876 |
| IRAK3   | interleukin 1 receptor associated kinase 3       |    -3.67 | 3.8e-48 |      15168 |
| PFKFB2  | 6-phosphofructo-2-kinase/fructose-2,6-biphosphat |    -5.18 | 1.2e-46 |       7633 |
| GADD45A | growth arrest and DNA damage inducible alpha     |    -4.04 | 7.3e-46 |       2942 |
| GAS7    | growth arrest specific 7                         |    -2.61 | 3.6e-45 |      20054 |
| METTL9  | methyltransferase 9, His-X-His N1(pi)-histidine  |    -2.51 | 8e-44   |      11670 |
| IL1R2   | interleukin 1 receptor type 2                    |    -4.92 | 4.7e-40 |      30964 |
| PDZD8   | PDZ domain containing 8                          |    -2.75 | 1.1e-39 |       1946 |
| SAMSN1  | SAM domain, SH3 domain and nuclear localization  |    -3.28 | 1.4e-39 |       3999 |
| AGTPBP1 | ATP/GTP binding carboxypeptidase 1               |    -2.72 | 1.1e-37 |       5759 |
| ENTPD7  | ectonucleoside triphosphate diphosphohydrolase 7 |    -4.81 | 1.3e-36 |        934 |
| IRS2    | insulin receptor substrate 2                     |    -3.41 | 3.8e-36 |       4092 |
| ARG1    | arginase 1                                       |    -5.55 | 4.7e-36 |       2891 |
| PECR    | peroxisomal trans-2-enoyl-CoA reductase          |    -2.46 | 5.7e-36 |        676 |
| QTMAN   | queuosine-tRNA mannosyltransferase               |    -2.2  | 6.3e-36 |       1240 |
| KLF7    | KLF transcription factor 7                       |    -2.4  | 6.7e-36 |       5407 |
| GNAQ    | G protein subunit alpha q                        |    -2.25 | 5.8e-34 |       5346 |
| GYG1    | glycogenin 1                                     |    -3.2  | 9.3e-34 |      12426 |
| RAB27A  | RAB27A, member RAS oncogene family               |    -1.9  | 4.1e-33 |       7605 |

![Heatmap Influenza_vs_Bacterial](figures/fig3_heatmap_top50_Influenza_vs_Bacterial.png)

## 4. Gene signatures

**Influenza-specific** (289 genes): DEG *up* in Influenza vs Healthy **and** up in Influenza vs Bacterial. Top 25 by padj (Influenza vs Bacterial):

| Gene     |   log2FC vs Healthy |   padj vs Healthy |   log2FC vs Bacterial |   padj vs Bacterial | Description                                  |
|:---------|--------------------:|------------------:|----------------------:|--------------------:|:---------------------------------------------|
| HERC6    |                2.33 |           2.6e-13 |                  3.88 |             2.6e-40 | HECT and RLD domain containing E3 ubiquitin  |
| DHX58    |                2.45 |           1.9e-13 |                  4    |             3.7e-39 | DExH-box helicase 58                         |
| USP18    |                4.16 |           6.8e-12 |                  7.03 |             9.1e-37 | ubiquitin specific peptidase 18              |
| OAS2     |                3.12 |           2e-15   |                  4.51 |             5.9e-36 | 2'-5'-oligoadenylate synthetase 2            |
| SHFL     |                1.46 |           1.3e-11 |                  2.43 |             4.9e-35 | shiftless antiviral inhibitor of ribosomal f |
| ISG15    |                3.77 |           1.3e-10 |                  6.44 |             9.6e-34 | ISG15 ubiquitin like modifier                |
| KLHDC7B  |                2.01 |           8.4e-15 |                  2.85 |             4.1e-33 | kelch domain containing 7B                   |
| PARP12   |                1.96 |           7.3e-12 |                  3.1  |             1.9e-32 | poly(ADP-ribose) polymerase family member 12 |
| CNP      |                1.6  |           1.1e-16 |                  2.11 |             1.9e-32 | 2',3'-cyclic nucleotide 3' phosphodiesterase |
| LY6E     |                3.24 |           1.8e-13 |                  4.72 |             1.1e-31 | lymphocyte antigen 6 family member E         |
| SSTR3    |                1.14 |           3.2e-05 |                  2.77 |             1.2e-31 | somatostatin receptor 3                      |
| OAS1     |                3.22 |           3.7e-16 |                  4.24 |             1.5e-31 | 2'-5'-oligoadenylate synthetase 1            |
| MX1      |                3.29 |           1.4e-12 |                  4.95 |             2e-31   | MX dynamin like GTPase 1                     |
| LGALS3BP |                2.25 |           2.3e-10 |                  3.73 |             4.1e-31 | galectin 3 binding protein                   |
| IRF7     |                3.02 |           2.5e-22 |                  3.29 |             6.3e-31 | interferon regulatory factor 7               |
| APOBEC3F |                1.34 |           8.9e-10 |                  2.28 |             1.4e-30 | apolipoprotein B mRNA editing enzyme catalyt |
| ZBP1     |                2.67 |           1.9e-15 |                  3.51 |             6.2e-30 | Z-DNA binding protein 1                      |
| SPATS2L  |                4.42 |           2.4e-19 |                  5.07 |             2.4e-29 | spermatogenesis associated serine rich 2 lik |
| OASL     |                3.25 |           1.3e-14 |                  4.35 |             3.3e-29 | 2'-5'-oligoadenylate synthetase like         |
| GALM     |                2.47 |           1.8e-13 |                  3.44 |             6.8e-29 | galactose mutarotase                         |
| MOV10    |                2.27 |           3.2e-13 |                  3.16 |             1.4e-28 | Mov10 RNA helicase                           |
| ZNF496   |                1.36 |           3.2e-08 |                  2.41 |             1.1e-27 | zinc finger protein 496                      |
| HSH2D    |                1.22 |           6.2e-05 |                  2.83 |             2.4e-27 | hematopoietic SH2 domain containing          |
| TRIM26   |                1.11 |           6.4e-16 |                  1.36 |             3.6e-27 | tripartite motif containing 26               |
| MT2A     |                3.65 |           3.4e-15 |                  4.59 |             3.7e-27 | metallothionein 2A                           |

**Bacterial-specific** (1,623 genes): DEG *up* in Bacterial vs Healthy **and** up in Bacterial vs Influenza (negative log2FC in Influenza vs Bacterial). Top 25:

| Gene    |   log2FC vs Healthy |   padj vs Healthy |   log2FC Flu vs Bact |   padj Flu vs Bact | Description                                  |
|:--------|--------------------:|------------------:|---------------------:|-------------------:|:---------------------------------------------|
| ATP9A   |                4.66 |           8.9e-51 |                -5.03 |            9.3e-53 | ATPase phospholipid transporting 9A          |
| SLC9D1  |                2.56 |           1.8e-47 |                -2.79 |            1.6e-50 | solute carrier family 9 member D1            |
| IRAK3   |                3.8  |           1.8e-57 |                -3.67 |            3.8e-48 | interleukin 1 receptor associated kinase 3   |
| PFKFB2  |                5.69 |           1.4e-62 |                -5.18 |            1.2e-46 | 6-phosphofructo-2-kinase/fructose-2,6-biphos |
| GADD45A |                4.78 |           1.4e-70 |                -4.04 |            7.3e-46 | growth arrest and DNA damage inducible alpha |
| GAS7    |                3    |           2.6e-66 |                -2.61 |            3.6e-45 | growth arrest specific 7                     |
| METTL9  |                2.35 |           4.6e-43 |                -2.51 |            8e-44   | methyltransferase 9, His-X-His N1(pi)-histid |
| IL1R2   |                4.72 |           2.6e-41 |                -4.92 |            4.7e-40 | interleukin 1 receptor type 2                |
| PDZD8   |                2.34 |           2.1e-32 |                -2.75 |            1.1e-39 | PDZ domain containing 8                      |
| SAMSN1  |                3.35 |           7.1e-46 |                -3.28 |            1.4e-39 | SAM domain, SH3 domain and nuclear localizat |
| AGTPBP1 |                2.14 |           1.7e-26 |                -2.72 |            1.1e-37 | ATP/GTP binding carboxypeptidase 1           |
| ENTPD7  |                4.65 |           2.3e-38 |                -4.81 |            1.3e-36 | ectonucleoside triphosphate diphosphohydrola |
| IRS2    |                2.65 |           9.6e-25 |                -3.41 |            3.8e-36 | insulin receptor substrate 2                 |
| ARG1    |                4.9  |           1.1e-31 |                -5.55 |            4.7e-36 | arginase 1                                   |
| PECR    |                1.93 |           2.7e-25 |                -2.46 |            5.7e-36 | peroxisomal trans-2-enoyl-CoA reductase      |
| QTMAN   |                1.58 |           2.6e-21 |                -2.2  |            6.3e-36 | queuosine-tRNA mannosyltransferase           |
| KLF7    |                2.27 |           5.4e-36 |                -2.4  |            6.7e-36 | KLF transcription factor 7                   |
| GNAQ    |                1.96 |           5.7e-29 |                -2.25 |            5.8e-34 | G protein subunit alpha q                    |
| GYG1    |                4.16 |           6.9e-63 |                -3.2  |            9.3e-34 | glycogenin 1                                 |
| RAB27A  |                1.85 |           3.4e-35 |                -1.9  |            4.1e-33 | RAB27A, member RAS oncogene family           |
| AGFG1   |                3.15 |           1.8e-49 |                -2.7  |            7.4e-33 | ArfGAP with FG repeats 1                     |
| GRB10   |                4.22 |           1.6e-44 |                -3.81 |            7.7e-33 | growth factor receptor bound protein 10      |
| DPY19L3 |                2.74 |           5.3e-31 |                -2.98 |            1e-32   | dpy-19 like C-mannosyltransferase 3          |
| SULT1B1 |                3.08 |           1.7e-34 |                -3.17 |            1e-32   | sulfotransferase family 1B member 1          |
| TBC1D14 |                2.29 |           4.7e-40 |                -2.17 |            1.9e-32 | TBC1 domain family member 14                 |

**Shared infection response** (326 up, 500 down): DEG in the same direction in both Influenza vs Healthy and Bacterial vs Healthy. Top 25 by the larger of the two padj:

| Gene     |   log2FC Flu vs Healthy |   padj Flu |   log2FC Bact vs Healthy |   padj Bact | Description                                  |
|:---------|------------------------:|-----------:|-------------------------:|------------:|:---------------------------------------------|
| RPL6     |                   -1.84 |    1.9e-20 |                    -2.32 |     2e-41   | ribosomal protein L6                         |
| PLSCR1   |                    3.01 |    3.3e-19 |                     2.84 |     3.9e-22 | phospholipid scramblase 1                    |
| RPS6     |                   -1.91 |    1.2e-18 |                    -2.47 |     1.2e-39 | ribosomal protein S6                         |
| RPL4     |                   -1.83 |    2e-18   |                    -2.06 |     1.9e-29 | ribosomal protein L4                         |
| RPS27A   |                   -2.31 |    1.3e-17 |                    -2.78 |     1.9e-32 | ribosomal protein S27a                       |
| RPL3     |                   -1.99 |    2.5e-17 |                    -2.4  |     1.5e-31 | ribosomal protein L3                         |
| EEF1A1   |                   -1.77 |    2.1e-16 |                    -1.84 |     9.7e-23 | eukaryotic translation elongation factor 1 a |
| RPS14    |                   -1.91 |    2.9e-16 |                    -2.41 |     2.3e-32 | ribosomal protein S14                        |
| RPS23    |                   -2.25 |    5.3e-16 |                    -2.67 |     1.5e-28 | ribosomal protein S23                        |
| RPS20    |                   -2.07 |    9e-16   |                    -2.72 |     8.4e-34 | ribosomal protein S20                        |
| EEF1B2   |                   -2.21 |    2.4e-15 |                    -2.78 |     2.1e-30 | eukaryotic translation elongation factor 1 b |
| RPL5     |                   -1.76 |    5.1e-15 |                    -2.17 |     1.3e-28 | ribosomal protein L5                         |
| RPS18    |                   -2.14 |    6.5e-15 |                    -2.85 |     5.3e-33 | ribosomal protein S18                        |
| RPL22    |                   -1.93 |    9.1e-15 |                    -2.41 |     6.5e-29 | ribosomal protein L22                        |
| RPS8     |                   -1.54 |    1.3e-14 |                    -2.01 |     7.6e-31 | ribosomal protein S8                         |
| H2BC21   |                    2.14 |    1.4e-14 |                     2.02 |     1.1e-16 | H2B clustered histone 21                     |
| RPL13AP5 |                   -1.86 |    1.7e-14 |                    -2.44 |     4.9e-31 | ribosomal protein L13a pseudogene 5          |
| SNHG29   |                   -1.74 |    3.3e-14 |                    -1.66 |     2e-16   | small nucleolar RNA host gene 29             |
| RPS5     |                   -1.87 |    5.5e-14 |                    -2.29 |     4e-26   | ribosomal protein S5                         |
| RPL27A   |                   -1.48 |    5.7e-14 |                    -2.14 |     4.9e-36 | ribosomal protein L27a                       |
| RPS3     |                   -1.54 |    6.6e-14 |                    -1.92 |     4.6e-27 | ribosomal protein S3                         |
| RPLP0    |                   -1.62 |    7.1e-14 |                    -1.8  |     1.2e-21 | ribosomal protein lateral stalk subunit P0   |
| RPL13A   |                   -1.68 |    1.1e-13 |                    -2.28 |     3.8e-31 | ribosomal protein L13a                       |
| RPL11    |                   -2.09 |    1.5e-13 |                    -2.81 |     2.2e-30 | ribosomal protein L11                        |
| RPS25    |                   -1.96 |    3.7e-13 |                    -2.68 |     2.4e-30 | ribosomal protein S25                        |

## 5. Pathway enrichment

Over-representation (hypergeometric, gseapy) of up- and down-regulated DEGs separately, background = all tested genes with an HGNC symbol, gene sets with 10-500 genes, BH-adjusted within each library. Number of terms with FDR < 0.05:

| contrast               | direction       |   n_genes |   GO_BP |   KEGG |   Reactome |
|:-----------------------|:----------------|----------:|--------:|-------:|-----------:|
| Bacterial vs Healthy   | up_in_Bacterial |      2407 |     452 |    135 |        163 |
| Bacterial vs Healthy   | up_in_Healthy   |      2985 |      38 |     18 |         44 |
| Influenza vs Bacterial | up_in_Bacterial |      1798 |     149 |     66 |         55 |
| Influenza vs Bacterial | up_in_Influenza |      1725 |      56 |     26 |         13 |
| Influenza vs Healthy   | up_in_Healthy   |       567 |      35 |     12 |         45 |
| Influenza vs Healthy   | up_in_Influenza |       629 |     156 |     22 |         35 |

### Influenza vs Healthy

**Higher in Influenza**

| Library   | Term                                            | Overlap   |     FDR | Example genes                                                |
|:----------|:------------------------------------------------|:----------|--------:|:-------------------------------------------------------------|
| GO BP     | Defense Response To Virus                       | 56/167    | 1.8e-35 | EIF2AK2, DDX60, IFI16, RNASE1, IFIT2, IRF1, IFI6, AIM2       |
| GO BP     | Defense Response To Symbiont                    | 49/129    | 4.7e-34 | EIF2AK2, DDX60, IFI16, RNASE1, IFIT2, IRF1, IFI6, AIM2       |
| Reactome  | Interferon Signaling                            | 52/172    | 1.5e-30 | EIF2AK2, UBE2L6, SP100, HERC5, IFIT2, GBP4, IRF1, IFI6       |
| Reactome  | Interferon Alpha/Beta Signaling                 | 32/58     | 1.9e-28 | IRF1, IFI6, IFIT2, RSAD2, USP18, STAT2, IFIT5, ISG15         |
| GO BP     | Negative Regulation Of Viral Process            | 28/54     | 1.6e-23 | EIF2AK2, IFI16, RSAD2, APOBEC3F, TRIM14, ZNFX1, IFIT5, ISG15 |
| GO BP     | Negative Regulation Of Viral Genome Replication | 24/48     | 1.5e-19 | EIF2AK2, IFI16, RSAD2, APOBEC3F, ZNFX1, IFIT5, ISG15, OAS1   |
| Reactome  | Interferon Gamma Signaling                      | 27/77     | 2.1e-17 | SP100, IRF1, GBP4, TRIM26, TRIM14, GBP1, OAS1, MT2A          |
| GO BP     | Regulation Of Viral Genome Replication          | 24/60     | 8.8e-17 | EIF2AK2, IFI16, RSAD2, APOBEC3F, ZNFX1, IFIT5, ISG15, OAS1   |
| GO BP     | Response To Cytokine                            | 27/109    | 5.1e-13 | EIF2AK2, IL1B, SP100, MEFV, LAMP3, ISG15, ADAR, SELL         |
| GO BP     | Response To Interferon-Beta                     | 14/25     | 5.7e-12 | PNPT1, PLSCR1, STAT1, SHFL, TRIM6, XAF1, IFITM2, OAS1        |

**Higher in Healthy**

| Library   | Term                                                                     | Overlap   |     FDR | Example genes                                         |
|:----------|:-------------------------------------------------------------------------|:----------|--------:|:------------------------------------------------------|
| Reactome  | Eukaryotic Translation Elongation                                        | 72/87     | 2.4e-90 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| Reactome  | Peptide Chain Elongation                                                 | 70/84     | 1.8e-88 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| Reactome  | Viral mRNA Translation                                                   | 70/88     | 8e-86   | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| Reactome  | Eukaryotic Translation Termination                                       | 69/87     | 1.6e-84 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| GO BP     | Cytoplasmic Translation                                                  | 71/93     | 5e-84   | RWDD1, RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29 |
| Reactome  | Selenocysteine Synthesis                                                 | 69/88     | 5.9e-84 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| Reactome  | Formation Of A Pool Of Free 40S Subunits                                 | 71/96     | 2.9e-83 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| Reactome  | Nonsense Mediated Decay (NMD) Independent Of Exon Junction Complex (EJC) | 69/90     | 7.5e-83 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| Reactome  | L13a-mediated Translational Silencing Of Ceruloplasmin Expression        | 72/106    | 4.1e-80 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |
| Reactome  | Response Of EIF2AK4 (GCN2) To Amino Acid Deficiency                      | 69/95     | 4.5e-80 | RPL11, RPS11, RPS21, RPL21, RPL8, RPL37, RPS29, RPS13 |

![Enrichment Influenza_vs_Healthy](figures/fig4_enrichment_Influenza_vs_Healthy.png)

### Bacterial vs Healthy

**Higher in Bacterial**

| Library   | Term                                            | Overlap   |     FDR | Example genes                                                |
|:----------|:------------------------------------------------|:----------|--------:|:-------------------------------------------------------------|
| Reactome  | Neutrophil Degranulation                        | 177/435   | 9e-41   | CANT1, CRISPLD2, CYSTM1, STBD1, C3AR1, ARL8A, CEACAM1, ENPP4 |
| Reactome  | Hemostasis                                      | 127/464   | 9.6e-12 | H3-3B, RCOR1, VEGFA, SDC1, CEACAM1, ITGAV, STXBP2, KCNMA1    |
| GO BP     | Inflammatory Response                           | 64/176    | 2.3e-10 | HP, HDAC4, CXCL5, SLC11A1, FOS, AZU1, NLRC4, MAPKAPK2        |
| KEGG      | Osteoclast differentiation                      | 47/115    | 3.7e-10 | LILRB4, MAPK13, TGFBR1, GRB2, IFNGR1, FOS, IL1B, JUNB        |
| GO BP     | Regulation Of Inflammatory Response             | 63/179    | 9.8e-10 | LPCAT3, MAPK13, CEBPA, NLRC4, S100A12, HCK, RB1, IL1B        |
| Reactome  | Signaling By Interleukins                       | 102/378   | 6.5e-09 | STAT5B, CA1, FOS, HCK, IL1B, FGF13, VEGFA, SDC1              |
| Reactome  | Extracellular Matrix Organization               | 62/191    | 1.6e-08 | COLGALT1, LTBP1, NCSTN, TIMP1, PSEN1, FGF13, SDC1, THBS1     |
| GO BP     | Defense Response To Bacterium                   | 47/123    | 2e-08   | GSDMC, SLC11A1, AZU1, NLRC4, S100A12, IL1B, AQP1, RAB1A      |
| GO BP     | Cellular Response To Oxygen-Containing Compound | 86/304    | 3.3e-08 | FOS, IL1B, TNFSF4, CHUK, ABL2, TNFAIP3, IL10, MAPK1          |
| KEGG      | Pathways in cancer                              | 104/407   | 4.7e-08 | STAT5B, FOS, RB1, VEGFA, CHUK, ITGAV, RUNX1, MAPK1           |

**Higher in Healthy**

| Library   | Term                                                | Overlap   |     FDR | Example genes                                           |
|:----------|:----------------------------------------------------|:----------|--------:|:--------------------------------------------------------|
| Reactome  | Eukaryotic Translation Elongation                   | 85/87     | 2.6e-59 | RPL5, RPL4, RPS27L, RPS25, RPL22, RPL31, RPS2, EEF1A2   |
| Reactome  | Peptide Chain Elongation                            | 82/84     | 2.5e-57 | RPL5, RPL4, RPS27L, RPS25, RPL22, RPL31, RPS2, RPS4Y1   |
| Reactome  | Formation Of A Pool Of Free 40S Subunits            | 89/96     | 9.3e-57 | RPL5, RPL4, RPS27L, EIF3G, RPS25, RPL22, RPL31, RPS2    |
| KEGG      | Ribosome                                            | 106/130   | 1.8e-55 | RPL5, RPL4, RPS27L, MRPL14, RPS25, RPL22, RPL31, MRPL24 |
| Reactome  | Selenocysteine Synthesis                            | 81/88     | 4.3e-51 | RPL5, RPL4, RPS27L, RPS25, RPL22, RPL31, RPS2, RPS4Y1   |
| Reactome  | Viral mRNA Translation                              | 81/88     | 4.3e-51 | RPL5, RPL4, RPS27L, RPS25, RPL22, RPL31, GNL3, RPS2     |
| Reactome  | Eukaryotic Translation Termination                  | 80/87     | 2e-50   | RPL5, RPL4, RPS27L, RPS25, RPL22, RPL31, RPS2, RPS4Y1   |
| GO BP     | Cytoplasmic Translation                             | 84/93     | 2.6e-50 | RWDD1, RPL5, RPL4, RPS25, RPL22, RPL31, RPS2, RPLP0P6   |
| GO BP     | Translation                                         | 143/230   | 1.9e-49 | RWDD1, MRPS22, RPL5, RPL4, MRPL48, FARS2, FARSB, MRPL14 |
| Reactome  | GTP Hydrolysis And Joining Of 60S Ribosomal Subunit | 90/107    | 2.1e-49 | RPL5, RPL4, RPS27L, EIF3G, RPS25, RPL22, RPL31, RPS2    |

![Enrichment Bacterial_vs_Healthy](figures/fig4_enrichment_Bacterial_vs_Healthy.png)

### Influenza vs Bacterial

**Higher in Influenza**

| Library   | Term                                         | Overlap   |     FDR | Example genes                                                          |
|:----------|:---------------------------------------------|:----------|--------:|:-----------------------------------------------------------------------|
| GO BP     | Defense Response To Virus                    | 55/167    | 1.1e-12 | EIF2AK2, APOBEC3C, TLR3, EXOSC5, DDX60, TRIM32, ZDHHC1, IFIT2          |
| GO BP     | Defense Response To Symbiont                 | 45/129    | 2.4e-11 | EIF2AK2, APOBEC3C, TLR3, EXOSC5, DDX60, IFIT2, IFI6, MAP3K14           |
| GO BP     | T Cell Activation                            | 34/83     | 1.1e-10 | ICOSLG, TRBC1, ZAP70, CRTAM, TNFRSF4, TRBC2, CD74, FOXP3               |
| Reactome  | Interferon Signaling                         | 52/172    | 1.5e-10 | EIF2AK2, UBE2L6, HERC5, IFIT2, HLA-DPA1, GBP4, IFI6, HLA-DQA1          |
| KEGG      | Allograft rejection                          | 19/31     | 2.5e-10 | CD40LG, HLA-DPA1, HLA-DQA1, HLA-DRB1, HLA-DOA, HLA-DMA, HLA-DRA, CD40  |
| KEGG      | Antigen processing and presentation          | 29/69     | 2.5e-10 | CTSL, CD8B2, HSPA8, CD74, HLA-DPA1, PSME1, CD4, HLA-DQA1               |
| KEGG      | Autoimmune thyroid disease                   | 19/31     | 2.5e-10 | CD40LG, HLA-DPA1, HLA-DQA1, HLA-DRB1, HLA-DOA, HLA-DMA, HLA-DRA, CD40  |
| KEGG      | Graft-versus-host disease                    | 20/34     | 2.5e-10 | HLA-DPA1, HLA-DQA1, HLA-DRB1, HLA-DOA, HLA-DMA, HLA-DRA, KIR2DL3, CD86 |
| KEGG      | Th1 and Th2 cell differentiation             | 32/80     | 2.5e-10 | ZAP70, IL12RB1, HLA-DPA1, CD4, HLA-DQA1, CD247, HLA-DRB1, HLA-DOA      |
| KEGG      | Intestinal immune network for IgA production | 21/38     | 2.5e-10 | ICOSLG, CD40LG, HLA-DPA1, MAP3K14, HLA-DQA1, ITGB7, HLA-DRB1, HLA-DOA  |

**Higher in Bacterial**

| Library   | Term                                       | Overlap   |     FDR | Example genes                                               |
|:----------|:-------------------------------------------|:----------|--------:|:------------------------------------------------------------|
| Reactome  | Neutrophil Degranulation                   | 125/435   | 6.4e-24 | CRISPLD2, CYSTM1, C3AR1, CEACAM1, ENPP4, ITGAV, MAPK1, SLPI |
| Reactome  | Extracellular Matrix Organization          | 52/191    | 3.1e-08 | COLGALT1, LTBP1, FGF13, ADAMTS5, VCAN, MFAP3, MMP14, ADAM17 |
| GO BP     | Phosphorylation                            | 78/385    | 1.3e-05 | HCK, STRADB, PPP4R1, CHUK, LATS1, STK3, MAPK1, MKNK1        |
| GO BP     | Protein Phosphorylation                    | 84/429    | 1.3e-05 | HCK, STRADB, PPP4R1, CHUK, ABL2, LATS1, STK3, MAPK1         |
| GO BP     | Endocytosis                                | 43/167    | 1.4e-05 | HEATR5A, SLC11A1, CLTC, JMJD6, WASF1, TLR4, AMPH, SORL1     |
| GO BP     | Response To Molecule Of Bacterial Origin   | 22/57     | 1.5e-05 | SLC11A1, CD24, NOCT, JAK2, TLR4, HMGB2, ADAM17, PTPN22      |
| KEGG      | Regulation of actin cytoskeleton           | 42/168    | 1.6e-05 | NCKAP1, IQGAP2, DIAPH3, MYL9, CRK, WASF1, BRAF, KRAS        |
| Reactome  | Hemostasis                                 | 86/464    | 2.6e-05 | RCOR1, CEACAM1, ITGAV, STXBP2, KCNMA1, MAPK1, MAFG, ITGA1   |
| Reactome  | Interleukin-4 And Interleukin-13 Signaling | 27/86     | 2.6e-05 | FOXO3, JAK2, FGF13, JAK3, S1PR1, IL10, ALOX5, RHOU          |
| KEGG      | Complement and coagulation cascades        | 19/51     | 5.6e-05 | TFPI, CR1, C3AR1, CD55, PROS1, SERPINB2, CD59, F8           |

![Enrichment Influenza_vs_Bacterial](figures/fig4_enrichment_Influenza_vs_Bacterial.png)

## 6. Interferon signature

Per-sample score = mean z-scored VST expression of the 58 expressed genes in Reactome *Interferon Alpha/Beta Signaling*. Mann-Whitney U, Bonferroni-adjusted over 3 comparisons.

| group_a   | group_b   |   median_a |   median_b |   p_value |   p_bonferroni |
|:----------|:----------|-----------:|-----------:|----------:|---------------:|
| Healthy   | Influenza |     -0.404 |      0.636 |   1.2e-06 |        3.7e-06 |
| Healthy   | Bacterial |     -0.404 |     -0.287 |   0.197   |        0.592   |
| Influenza | Bacterial |      0.636 |     -0.287 |   1.9e-06 |        5.8e-06 |

![IFN score](figures/fig7_interferon_score.png)

## 7. Classifier

Task: Influenza (positive class) vs bacterial pneumonia. All feature processing (log-CPM, expression filter, univariate selection, scaling) is inside the cross-validated pipeline, so test samples never inform feature selection.

**Hold-out test set** (stratified 70/30 split, scored once):

| model               |   roc_auc |   accuracy |   acc 95% CI low (exact) |   acc 95% CI high (exact) |   sensitivity_influenza |   specificity_bacterial |   TP |   FN |   TN |   FP |   n_train |   n_test | best_params                                      |
|:--------------------|----------:|-----------:|-------------------------:|--------------------------:|------------------------:|------------------------:|-----:|-----:|-----:|-----:|----------:|---------:|:-------------------------------------------------|
| Logistic regression |         1 |          1 |                    0.735 |                         1 |                       1 |                       1 |    5 |    0 |    7 |    0 |        28 |       12 | {"model__C": 0.01, "select__k": 10}              |
| Random forest       |         1 |          1 |                    0.735 |                         1 |                       1 |                       1 |    5 |    0 |    7 |    0 |        28 |       12 | {"model__max_features": "sqrt", "select__k": 50} |

With only 12 test samples the hold-out estimate is very uncertain (a bootstrap AUC interval is degenerate under perfect separation, so the exact binomial CI on accuracy is shown instead). The nested CV below is the more reliable estimate.


**Nested repeated cross-validation** (outer 5-fold x 10 repeats, inner 4-fold grid search), with non-transcriptomic baselines:

| model                                           |   auc_mean_over_repeats |   auc_sd_over_repeats |   balanced_accuracy_mean |   sensitivity_mean |   specificity_mean |
|:------------------------------------------------|------------------------:|----------------------:|-------------------------:|-------------------:|-------------------:|
| Logistic regression                             |                   1     |                 0     |                    0.98  |              1     |              0.961 |
| Random forest                                   |                   1     |                 0     |                    0.985 |              1     |              0.97  |
| Age only (baseline)                             |                   0.945 |                 0.005 |                    0.811 |              0.882 |              0.739 |
| Age + sex (baseline)                            |                   0.912 |                 0.04  |                    0.806 |              0.865 |              0.748 |
| Type-I IFN score (untrained, a priori gene set) |                   0.946 |               nan     |                  nan     |            nan     |            nan     |

**Permutation test** (logistic regression, k = 50, C = 1, 5-fold CV): observed AUC 1.000; null mean 0.498 (95th pct 0.709); p = 0.0050 (200 permutations; minimum attainable p = 0.0050).

![ROC](figures/fig5_classifier_roc.png)

![Confusion](figures/fig6_confusion_matrices.png)

## 8. Classifier genes

**Most stably selected genes** - fraction of the 50 outer-fold logistic-regression fits in which the gene was selected (independent of any single refit). DE columns from the Influenza vs Bacterial contrast:

| Gene            |   Selected in % of folds |   DE log2FC (Flu/Bact) |   DE padj | Higher in   |
|:----------------|-------------------------:|-----------------------:|----------:|:------------|
| USP18           |                      100 |                   7.03 |   9.1e-37 | Influenza   |
| SIGLEC1         |                      100 |                   6.11 |   1.8e-24 | Influenza   |
| HERC6           |                      100 |                   3.88 |   2.6e-40 | Influenza   |
| OAS2            |                       98 |                   4.51 |   5.9e-36 | Influenza   |
| CNP             |                       60 |                   2.11 |   1.9e-32 | Influenza   |
| GAS7            |                       56 |                  -2.61 |   3.6e-45 | Bacterial   |
| SHFL            |                       52 |                   2.43 |   4.9e-35 | Influenza   |
| OAS1            |                       40 |                   4.24 |   1.5e-31 | Influenza   |
| TRIM26          |                       36 |                   1.36 |   3.6e-27 | Influenza   |
| AXL             |                       34 |                   6.35 |   1.3e-22 | Influenza   |
| PARP12          |                       32 |                   3.1  |   1.9e-32 | Influenza   |
| DHX58           |                       32 |                   4    |   3.7e-39 | Influenza   |
| VNN1            |                       22 |                  -5.07 |   3.7e-31 | Bacterial   |
| IRAK3           |                       22 |                  -3.67 |   3.8e-48 | Bacterial   |
| MX1             |                       18 |                   4.95 |   2e-31   | Influenza   |
| LY6E            |                       18 |                   4.72 |   1.1e-31 | Influenza   |
| OTOF            |                       16 |                   7.26 |   1e-18   | Influenza   |
| OAS3            |                       14 |                   4.86 |   9.3e-24 | Influenza   |
| SSTR3           |                       12 |                   2.77 |   1.2e-31 | Influenza   |
| KLHL2           |                       12 |                  -3.56 |   2.5e-31 | Bacterial   |
| SLC9D1          |                       12 |                  -2.79 |   1.6e-50 | Bacterial   |
| MX1-AS1         |                       12 |                   5.34 |   9.8e-09 | Influenza   |
| ENSG00000280007 |                       12 |                   3.38 |   1e-10   | Influenza   |
| KLF7            |                       10 |                  -2.4  |   6.7e-36 | Bacterial   |
| CMTR1           |                        8 |                   2.18 |   4.1e-25 | Influenza   |

**Final logistic-regression model refit on all samples** (10 genes; standardised coefficients, positive = pushes towards Influenza). `age rho` = Spearman correlation with age *within the bacterial group* (ages 33-87) - a check on whether a gene tracks age rather than infection type:

| Gene    |   Coefficient | Higher in   |   Selected in % of folds |   DE log2FC |   DE padj |   age rho (bacterial) |   age p |
|:--------|--------------:|:------------|-------------------------:|------------:|----------:|----------------------:|--------:|
| USP18   |         0.103 | Influenza   |                      100 |        7.03 |   9.1e-37 |                 -0.3  |   0.167 |
| HERC6   |         0.103 | Influenza   |                      100 |        3.88 |   2.6e-40 |                 -0.03 |   0.904 |
| SIGLEC1 |         0.102 | Influenza   |                      100 |        6.11 |   1.8e-24 |                 -0.21 |   0.338 |
| GAS7    |        -0.102 | Bacterial   |                       56 |       -2.61 |   3.6e-45 |                  0.04 |   0.847 |
| CNP     |         0.1   | Influenza   |                       60 |        2.11 |   1.9e-32 |                 -0.03 |   0.898 |
| TRIM26  |         0.1   | Influenza   |                       36 |        1.36 |   3.6e-27 |                 -0.14 |   0.524 |
| OAS2    |         0.099 | Influenza   |                       98 |        4.51 |   5.9e-36 |                  0.01 |   0.971 |
| OAS1    |         0.098 | Influenza   |                       40 |        4.24 |   1.5e-31 |                  0    |   0.986 |
| SHFL    |         0.098 | Influenza   |                       52 |        2.43 |   4.9e-35 |                 -0.05 |   0.811 |
| PARP12  |         0.098 | Influenza   |                       32 |        3.1  |   1.9e-32 |                  0    |   0.989 |

0 of 10 final-model genes have a nominal (uncorrected) age association (p < 0.05) within the bacterial group.

**Random forest - top 15 genes by impurity importance** (final model refit on all samples):

| symbol   | gene_id         |   rf_importance |
|:---------|:----------------|----------------:|
| OAS3     | ENSG00000111331 |          0.0467 |
| UBA7     | ENSG00000182179 |          0.0333 |
| ATP13A1  | ENSG00000105726 |          0.0333 |
| SSTR3    | ENSG00000278195 |          0.0333 |
| ZNF496   | ENSG00000162714 |          0.0333 |
| TRIM26   | ENSG00000234127 |          0.03   |
| USP18    | ENSG00000184979 |          0.03   |
| AGRN     | ENSG00000188157 |          0.03   |
| HERC6    | ENSG00000138642 |          0.03   |
| IFI44L   | ENSG00000137959 |          0.03   |
| CNP      | ENSG00000173786 |          0.0267 |
| PYGL     | ENSG00000100504 |          0.0267 |
| PARP12   | ENSG00000059378 |          0.0267 |
| GAS7     | ENSG00000007237 |          0.0267 |
| DHX58    | ENSG00000108771 |          0.0267 |

![Classifier genes](figures/fig8_classifier_genes.png)

## 9. Extension: infected nasal epithelium (GSE137747)

In-vitro differentiated nasal epithelial cells from 10 donors, 0 h (uninfected) and 8 / 24 / 48 h after influenza infection ([GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137747)). PyDESeq2 `~ donor + time` (paired). 3 samples whose GEO title and characteristics give different time points were excluded: `S19-1 48h`, `S02-1 48h`, `33-3 48h`.

| contrast   |   n_donors |   genes_tested |   DEGs_up |   DEGs_down |
|:-----------|-----------:|---------------:|----------:|------------:|
| 8h vs 0h   |         10 |          15929 |        65 |          36 |
| 24h vs 0h  |          7 |          17327 |       645 |         239 |
| 48h vs 0h  |          7 |          17676 |       825 |         909 |

**Overlap with the blood influenza signature** (genes up in Influenza vs Healthy blood; hypergeometric test over genes tested in both datasets; Spearman correlation of log2FC):

| nasal_contrast   |   genes_in_common |   nasal_up |   blood_flu_up |   overlap_up |   expected_overlap |   hypergeom_p |   spearman_LFC_all_common |   IFNab_genes |   IFNab_genes_up_nasal |   spearman_LFC_IFNab_genes |
|:-----------------|------------------:|-----------:|---------------:|-------------:|-------------------:|--------------:|--------------------------:|--------------:|-----------------------:|---------------------------:|
| 8h vs 0h         |             13523 |         52 |            491 |           35 |                1.9 |      1.5e-38  |                     0.085 |            57 |                     16 |                      0.687 |
| 24h vs 0h        |             14255 |        523 |            513 |          208 |               18.8 |      1.5e-173 |                     0.232 |            58 |                     35 |                      0.791 |
| 48h vs 0h        |             14424 |        644 |            517 |          219 |               23.1 |      2.1e-166 |                     0.219 |            58 |                     38 |                      0.77  |

Shared up-regulated genes at 48h vs 0h (first 40 by nasal padj): OAS2, OAS3, IFI27, OAS1, IFIT5, BATF2, IRF7, IFI6, USP18, RSAD2, IFIT1, TAP1, STAT1, RIGI, PPM1K, EIF2AK2, IFI44L, IFI44, TRIM21, DDX60L, MX2, PARP9, IFIT3, HSH2D, IFIT2, FBXO6, PARP14, IFI35, ISG15, MX1, IFITM1, HERC6, SAMD9L, TRIM69, TRIM5, BST2, WARS1, OASL, PML, DTX3L

**Nasal IFN-α/β score vs 0 h** (paired Wilcoxon signed-rank; with 7 donors the smallest attainable p is 0.0156):

| comparison   |   n_donors |   median_0h |   median_t |   wilcoxon_p |
|:-------------|-----------:|------------:|-----------:|-------------:|
| 8h vs 0h     |         10 |      -0.566 |     -0.298 |        0.004 |
| 24h vs 0h    |          7 |      -0.535 |      0.846 |        0.016 |
| 48h vs 0h    |          7 |      -0.535 |      0.856 |        0.016 |

**Top enriched terms among nasal up-regulated genes:**

| contrast   | library   | Term                                            | Overlap   |     FDR |
|:-----------|:----------|:------------------------------------------------|:----------|--------:|
| 24h vs 0h  | GO_BP     | Defense Response To Symbiont                    | 64/127    | 1.3e-53 |
| 24h vs 0h  | GO_BP     | Defense Response To Virus                       | 70/165    | 1.3e-52 |
| 48h vs 0h  | GO_BP     | Defense Response To Symbiont                    | 63/127    | 8.7e-46 |
| 48h vs 0h  | GO_BP     | Defense Response To Virus                       | 69/165    | 2.1e-44 |
| 24h vs 0h  | Reactome  | Interferon Signaling                            | 60/177    | 5.2e-38 |
| 48h vs 0h  | Reactome  | Interferon Alpha/Beta Signaling                 | 39/60     | 2e-34   |
| 48h vs 0h  | Reactome  | Interferon Signaling                            | 62/178    | 2e-34   |
| 24h vs 0h  | Reactome  | Interferon Alpha/Beta Signaling                 | 36/60     | 1.7e-33 |
| 8h vs 0h   | GO_BP     | Defense Response To Virus                       | 25/163    | 4.5e-31 |
| 8h vs 0h   | GO_BP     | Defense Response To Symbiont                    | 22/125    | 1.3e-28 |
| 24h vs 0h  | GO_BP     | Negative Regulation Of Viral Genome Replication | 29/51     | 1.6e-25 |
| 48h vs 0h  | GO_BP     | Negative Regulation Of Viral Process            | 32/57     | 7e-25   |
| 8h vs 0h   | Reactome  | Interferon Alpha/Beta Signaling                 | 16/59     | 8.6e-24 |
| 8h vs 0h   | Reactome  | Interferon Signaling                            | 19/175    | 9.4e-21 |
| 8h vs 0h   | Reactome  | Antiviral Mechanism By IFN-stimulated Genes     | 11/83     | 1.1e-12 |

![Nasal IFN](figures/fig9_nasal_ifn_timecourse.png)

![Blood vs nasal](figures/fig10_blood_vs_nasal_lfc.png)

---
*Self-initiated learning project. Single cohort, not externally validated; the classifier is a demonstration, not a clinical tool.*
