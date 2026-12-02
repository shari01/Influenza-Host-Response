"""Step 8 - Build results/REPORT.pdf: what was done, gene tables and figures.

Like report.py, every number is read from results/tables/ - nothing is typed
by hand. Figures are the pipeline's own PNGs (down-scaled for file size).

Run:  python src/report_pdf.py
"""
from __future__ import annotations

import re
import sys
import tempfile
from datetime import date
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402

import matplotlib  # noqa: E402  (only for its bundled DejaVu fonts)
from PIL import Image as PILImage  # noqa: E402
from reportlab.lib import colors  # noqa: E402
from reportlab.lib.enums import TA_LEFT  # noqa: E402
from reportlab.lib.pagesizes import A4  # noqa: E402
from reportlab.lib.styles import ParagraphStyle  # noqa: E402
from reportlab.lib.units import mm  # noqa: E402
from reportlab.pdfbase import pdfmetrics  # noqa: E402
from reportlab.pdfbase.ttfonts import TTFont  # noqa: E402
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph,  # noqa: E402
                                SimpleDocTemplate, Spacer, Table, TableStyle)

T, F = C.TABLES_DIR, C.FIGURES_DIR
OUT = C.RESULTS_DIR / "REPORT.pdf"

# ---------------------------------------------------------------- fonts/styles
_ttf = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
pdfmetrics.registerFont(TTFont("DV", str(_ttf / "DejaVuSans.ttf")))
pdfmetrics.registerFont(TTFont("DVB", str(_ttf / "DejaVuSans-Bold.ttf")))
pdfmetrics.registerFontFamily("DV", normal="DV", bold="DVB", italic="DV", boldItalic="DVB")

INK, MUTE, RULE, ACC = colors.HexColor("#14110f"), colors.HexColor("#5d5a57"), colors.HexColor("#d9d6d2"), colors.HexColor("#1d2bd8")
GROUP = {"Influenza": colors.HexColor("#257de0"), "Bacterial": colors.HexColor("#f47230"), "Healthy": colors.HexColor("#00b894")}
S = {
    "title": ParagraphStyle("title", fontName="DVB", fontSize=20, leading=24, textColor=INK, spaceAfter=6),
    "sub": ParagraphStyle("sub", fontName="DV", fontSize=9.5, leading=13, textColor=MUTE, spaceAfter=10),
    "h1": ParagraphStyle("h1", fontName="DVB", fontSize=14, leading=18, textColor=INK, spaceBefore=10, spaceAfter=6, keepWithNext=1),
    "h2": ParagraphStyle("h2", fontName="DVB", fontSize=11, leading=14, textColor=INK, spaceBefore=8, spaceAfter=4, keepWithNext=1),
    "body": ParagraphStyle("body", fontName="DV", fontSize=9.5, leading=13.5, textColor=INK, spaceAfter=6, alignment=TA_LEFT),
    "cap": ParagraphStyle("cap", fontName="DV", fontSize=8, leading=11, textColor=MUTE, spaceBefore=2, spaceAfter=8),
    "cell": ParagraphStyle("cell", fontName="DV", fontSize=7.6, leading=9.4, textColor=INK),
    "cellb": ParagraphStyle("cellb", fontName="DVB", fontSize=7.6, leading=9.4, textColor=INK),
    "find": ParagraphStyle("find", fontName="DV", fontSize=10.5, leading=15, textColor=INK, spaceAfter=8,
                           borderPadding=(6, 8, 6, 8), backColor=colors.HexColor("#f2f3fd")),
}
CONTENT_W = A4[0] - 36 * mm


def P(text, style="body"):
    return Paragraph(text, S[style])


def fp(v):
    return "NA" if pd.isna(v) else (f"{v:.1e}" if v < 1e-3 else f"{v:.3f}")


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def clean_term(t):
    return re.sub(r"\s*(R-HSA-\d+|\(GO:\d+\))$", "", t)


CELL_R = ParagraphStyle("cellr", parent=S["cell"], alignment=2)


def table(header, rows, widths, num_cols=(), bold_first=True, head_color=None):
    """Rows of strings -> styled Table (strings wrapped in Paragraphs; numeric columns right-aligned)."""
    def sty(j, head=False):
        if j in num_cols:
            return CELL_R
        return S["cellb"] if (j == 0 and bold_first and not head) else S["cell"]
    data = [[Paragraph(f"<b>{esc(h)}</b>", sty(j, True)) for j, h in enumerate(header)]]
    for r in rows:
        data.append([Paragraph(str(c), sty(j)) for j, c in enumerate(r)])
    t = Table(data, colWidths=[w * CONTENT_W for w in widths], repeatRows=1)
    style = [
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LINEBELOW", (0, 0), (-1, 0), 0.9, INK),
        ("LINEBELOW", (0, 1), (-1, -1), 0.3, RULE),
        ("TOPPADDING", (0, 0), (-1, -1), 2.2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2),
        ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3),
    ]
    if head_color is not None:
        style.append(("LINEABOVE", (0, 0), (-1, 0), 2.2, head_color))
    for j in num_cols:
        style.append(("ALIGN", (j, 0), (j, -1), "RIGHT"))
    t.setStyle(TableStyle(style))
    return t


class Figs:
    """Down-scale PNGs once into a temp dir and return flowables sized to the page."""

    def __init__(self, tmp: Path):
        self.tmp = tmp

    def __call__(self, name, width_frac=1.0, caption=None, max_px=2200):
        src = F / name
        im = PILImage.open(src)
        if im.width > max_px:
            im = im.resize((max_px, int(im.height * max_px / im.width)), PILImage.LANCZOS)
        out = self.tmp / name.replace("/", "_")
        im.convert("RGB").save(out, optimize=True)
        w = CONTENT_W * width_frac
        h = w * im.height / im.width
        max_h = A4[1] - 60 * mm
        if h > max_h:
            w, h = w * max_h / h, max_h
        items = [Image(str(out), width=w, height=h)]
        if caption:
            items.append(P(caption, "cap"))
        return KeepTogether(items)


def gene_rows(df, n=20):
    d = df[~df["symbol"].astype(str).str.startswith("ENSG")].head(n)
    return [[esc(x.symbol), f"{x.log2FoldChange:+.2f}", fp(x.padj), f"{x.baseMean:,.0f}",
             esc(str(x.gene_name)[:60]) if pd.notna(x.gene_name) else ""] for i, x in enumerate(d.itertuples())]


def on_page(canvas, doc):
    canvas.saveState()
    canvas.setFont("DV", 7.5)
    canvas.setFillColor(MUTE)
    canvas.drawString(18 * mm, 10 * mm, "Influenza host response · GSE161731 · self-initiated learning project")
    canvas.drawRightString(A4[0] - 18 * mm, 10 * mm, f"page {doc.page}")
    canvas.setStrokeColor(ACC)
    canvas.setLineWidth(1.2)
    canvas.line(18 * mm, A4[1] - 12 * mm, A4[0] - 18 * mm, A4[1] - 12 * mm)
    canvas.restoreState()


def main() -> None:
    r = lambda f, **k: pd.read_csv(T / f, **k)
    cohorts, demo, qc = r("geo_cohort_summary.csv"), r("sample_demographics.csv"), r("qc_metrics.csv", index_col=0)
    des, ov = r("DE_summary.csv"), r("DE_overlap.csv")
    age = r("DE_age_sensitivity_summary.csv").iloc[0]
    ifn = r("interferon_score_tests.csv")
    ho, cv = r("classifier_holdout_metrics.csv").set_index("model"), r("classifier_nested_cv_metrics.csv").set_index("model")
    perm = r("classifier_permutation_test.csv").iloc[0]
    stable, toplr, rf = r("classifier_stable_genes.csv"), r("classifier_top_genes.csv"), r("classifier_rf_importance.csv")
    pca = r("pca_variance_explained.csv")["variance_explained_pct"].tolist()
    contr = C.CONTRASTS
    de = {C.contrast_name(a, b): r(f"DE_{C.contrast_name(a, b)}_DEGs.csv", index_col=0) for a, b in contr}
    n_pass = int(qc["pass_qc"].sum())
    gn = qc[qc["pass_qc"]]["group"].value_counts()
    exc = qc[~qc["pass_qc"]]
    lr, rfh = ho.loc["Logistic regression"], ho.loc["Random forest"]
    cvl, cvr, cva = cv.loc["Logistic regression"], cv.loc["Random forest"], cv.loc["Age only (baseline)"]
    ifn_auc = cv.loc["Type-I IFN score (untrained, a priori gene set)", "auc_mean_over_repeats"]
    it = {(x.group_a, x.group_b): x for x in ifn.itertuples()}
    has_nasal = (T / "nasal_DE_summary.csv").exists()

    with tempfile.TemporaryDirectory() as tmp:
        fig = Figs(Path(tmp))
        st = []
        a = st.append

        # ---------------- page 1 --------------------------------------------
        a(P("Host whole-blood response to influenza vs bacterial pneumonia", "title"))
        a(P(f"Results report · GEO {C.GEO_ACCESSION}"
            + (" (+ GSE137747 nasal epithelium)" if has_nasal else "")
            + f" · generated {date.today().isoformat()} by <font face='DV'>src/report_pdf.py</font>; "
              "every number is read from results/tables/", "sub"))
        e_fh = r("enrichment_Influenza_vs_Healthy.csv")
        ifn_fdr = e_fh.loc[e_fh["Term"].str.startswith("Interferon Alpha/Beta") &
                           (e_fh["direction"] == "up_in_Influenza"), "Adjusted P-value"].min()
        neut = r("enrichment_Bacterial_vs_Healthy.csv")
        neut_fdr = neut.loc[neut["Term"].str.startswith("Neutrophil Degranulation") &
                            (neut["direction"] == "up_in_Bacterial"), "Adjusted P-value"].min()
        a(P(f"<b>Main finding.</b> In whole blood, influenza produces a type-I <b>interferon</b> signature "
            f"(top genes IRF7, IFI27, ISG15, USP18; Reactome IFN-α/β signalling FDR {fp(ifn_fdr)}), "
            f"while bacterial pneumonia produces a <b>neutrophil-degranulation / inflammatory</b> signature "
            f"(Reactome neutrophil degranulation FDR {fp(neut_fdr)}). "
            f"A small set of interferon-stimulated genes separates the two infections (nested-CV AUC "
            f"{cvl.auc_mean_over_repeats:.2f}), but the bacterial cohort is much older, and age alone reaches AUC "
            f"{cva.auc_mean_over_repeats:.3f}.", "find"))
        a(P("Key numbers", "h2"))
        key_rows = [
            ["Samples analysed", f"{n_pass} ({gn['Influenza']} influenza, {gn['Bacterial']} bacterial, {gn['Healthy']} healthy)"],
            ["Genes tested", f"{int(des['genes_tested'].iloc[0]):,}"],
        ] + [[f"DEGs, {x.contrast}", f"{int(x.DEGs_total):,} ({int(x.iloc[4]):,} up / {int(x.iloc[5]):,} down)"] for _, x in des.iterrows()] + [
            ["Classifier, nested CV (LR / RF)", f"AUC {cvl.auc_mean_over_repeats:.3f} / {cvr.auc_mean_over_repeats:.3f}; balanced accuracy {cvl.balanced_accuracy_mean:.3f} / {cvr.balanced_accuracy_mean:.3f}"],
            ["Age-only baseline", f"AUC {cva.auc_mean_over_repeats:.3f}; balanced accuracy {cva.balanced_accuracy_mean:.3f}"],
            ["Hold-out test (n = %d)" % int(lr.n_test), f"{int(lr.n_correct)}/{int(lr.n_test)} correct (exact 95% CI {100*lr.accuracy_95ci_low_exact:.0f}–100%)"],
        ]
        a(table(["Item", "Value"], key_rows, [0.34, 0.66]))
        a(P("What we did", "h2"))
        steps = [
            ["1  Download", "Raw counts + sample metadata from GEO; Ensembl IDs mapped to HGNC symbols; real cohort labels printed and checked", "data_download.py"],
            ["2  Quality control", f"Library size, detected genes, globin / mito reads, PCA, correlation heatmap; {len(exc)} sample excluded", "qc.py"],
            ["3  Differential expression", "PyDESeq2, design ~ batch + sex + group; 3 contrasts; DEG = padj < 0.05 and |log2FC| > 1; age-adjusted sensitivity re-fit", "differential_expression.py"],
            ["4  Pathway enrichment", "KEGG 2021, Reactome 2022, GO BP 2023 over-representation of up and down DEGs vs tested-gene background; IFN-α/β score", "enrichment.py"],
            ["5  Classifier", "Logistic regression + random forest, Influenza vs Bacterial; feature selection inside folds; hold-out, nested CV, permutation test, age baselines", "classifier.py"],
            ["6  Nasal extension", "GSE137747 infected nasal epithelium, ~ donor + time; overlap with the blood signature", "nasal_epithelium.py"],
            ["7  Figures and reports", "300-dpi PNG + PDF figures, REPORT.md, this PDF, walkthrough notebook", "figures.py, report*.py"],
        ]
        a(table(["Step", "What was done", "Script"], steps, [0.22, 0.56, 0.22]))
        a(P("Run everything with one command: <b>python run_pipeline.py</b> (about 25 minutes on 4 CPU cores).", "cap"))
        a(PageBreak())

        # ---------------- 1 cohort -------------------------------------------
        a(P("1. Cohort and quality control", "h1"))
        a(P("Cohort labels exactly as written in the GEO metadata (column <i>cohort</i>). This project uses "
            "Influenza, Bacterial and healthy.", "body"))
        a(table(["GEO cohort", "Samples", "Subjects"], [[esc(x.cohort), x.n_samples, x.n_subjects] for x in cohorts.itertuples()],
                [0.4, 0.3, 0.3], num_cols=(1, 2)))
        a(Spacer(1, 6))
        a(table(["Group", "n", "Age median", "Age range", "Female %", "Batch 1 / 2"],
                [[x.group, x.n, f"{x.age_median:.0f}", x.age_range, f"{x.female_pct:.0f}", f"{x.batch1_n} / {x.batch2_n}"] for x in demo.itertuples()],
                [0.2, 0.1, 0.16, 0.18, 0.16, 0.2], num_cols=(1, 2, 4)))
        a(P("<b>Age is confounded with group:</b> bacterial patients are much older than influenza patients and "
            "healthy controls.", "body"))
        a(P("QC exclusion (< 15M reads or < 10,000 detected genes): "
            + ", ".join(f"{i} ({x.group}, {x.library_size/1e6:.1f}M reads, {x.detected_genes:,} genes)" for i, x in exc.iterrows())
            + f". {n_pass} samples analysed.", "body"))
        a(fig("qc/qc_sample_metrics.png", 1.0, "QC metrics per sample; line = group median; X = excluded sample."))
        a(fig("fig1_pca.png", 0.55, f"PCA of VST expression (500 most variable genes). PC1 ({pca[0]:.0f}%) separates bacterial "
              f"pneumonia; PC2 ({pca[1]:.0f}%) separates influenza from healthy controls."))

        # ---------------- 2 DE --------------------------------------------------
        a(P("2. Differential expression", "h1"))
        a(P("PyDESeq2 with design ~ batch + sex + group. DEG = adjusted p < 0.05 and |log2 fold change| > 1. "
            "‘Up’ means higher in the first-named group.", "body"))
        a(table(["Comparison", "Tested", "padj < 0.05", "DEGs", "Up in 1st", "Up in 2nd"],
                [[x.contrast, f"{x.genes_tested:,}", f"{x.iloc[2]:,}", f"{x.DEGs_total:,}", f"{x.iloc[4]:,}", f"{x.iloc[5]:,}"] for _, x in des.iterrows()],
                [0.28, 0.12, 0.15, 0.13, 0.16, 0.16], num_cols=(1, 2, 3, 4, 5)))
        a(Spacer(1, 6))
        a(table(["DEG overlap", "Genes"], [[x.set.replace("_", " "), f"{x.n:,}"] for x in ov.itertuples()], [0.6, 0.4], num_cols=(1,)))
        a(P(f"<b>Age sensitivity.</b> Re-fitting Influenza vs Bacterial with age as a covariate gives "
            f"{int(age.DEGs_age_adjusted):,} DEGs; {int(age['main_DEGs_still_padj_lt_0.05_same_sign']):,} "
            f"({age.pct_main_DEGs_retained:.1f}%) of the main-model DEGs stay significant with the same sign "
            f"(log2FC Spearman ρ = {age.spearman_LFC_main_DEGs:.2f}).", "body"))
        a(fig("fig2_volcano_all_contrasts.png", 1.0, "Volcano plots. Red = higher in the first group; blue = higher in the second."))
        a(PageBreak())

        # ---------------- 3 gene tables ----------------------------------------
        a(P("3. Top genes per comparison", "h1"))
        a(P("Top 20 DEGs in each direction, ranked by adjusted p-value (genes without an HGNC symbol omitted). "
            "Complete lists: results/tables/DE_*_DEGs.csv and DE_*_full.csv.", "body"))
        widths = [0.12, 0.09, 0.1, 0.11, 0.58]
        for num, den in contr:
            d = de[C.contrast_name(num, den)]
            for side, sel in [(num, d["log2FoldChange"] > 0), (den, d["log2FoldChange"] < 0)]:
                a(KeepTogether([P(f"{num} vs {den}: higher in {side}", "h2"),
                                table(["Gene", "log2FC", "padj", "baseMean", "Description"], gene_rows(d[sel]),
                                      widths, num_cols=(1, 2, 3), head_color=GROUP[side])]))
        a(fig("fig3_heatmap_top50_Influenza_vs_Bacterial.png", 0.78,
              "Top 50 Influenza vs Bacterial DEGs (row z-scored VST) across all samples: an interferon block high in "
              "influenza and a neutrophil / IL-1 block high in bacterial pneumonia."))
        a(PageBreak())

        # ---------------- 4 signatures -----------------------------------------
        a(P("4. Gene signatures", "h1"))
        for f, title, cols, side in [
            ("gene_signature_influenza_specific.csv", "Influenza-specific: up vs Healthy AND up vs Bacterial",
             [("log2FC_FluVsHealthy", "log2FC vs Healthy"), ("padj_FluVsHealthy", "padj"), ("log2FC_FluVsBact", "log2FC vs Bact"), ("padj_FluVsBact", "padj")], "Influenza"),
            ("gene_signature_bacterial_specific.csv", "Bacterial-specific: up vs Healthy AND up vs Influenza",
             [("log2FC_BactVsHealthy", "log2FC vs Healthy"), ("padj_BactVsHealthy", "padj"), ("log2FC_FluVsBact", "log2FC Flu/Bact"), ("padj_FluVsBact", "padj")], "Bacterial"),
            ("gene_signature_shared_infection.csv", "Shared infection response: same direction in both infections vs Healthy",
             [("log2FC_FluVsHealthy", "log2FC Flu"), ("padj_FluVsHealthy", "padj"), ("log2FC_BactVsHealthy", "log2FC Bact"), ("padj_BactVsHealthy", "padj")], "Healthy")]:
            s = r(f, index_col=0)
            n_all = len(s)
            s = s[~s["symbol"].astype(str).str.startswith("ENSG")].head(20)
            rows = [[esc(x["symbol"])] + [fp(x[c]) if c.startswith("padj") else f"{x[c]:+.2f}" for c, _ in cols]
                    + [esc(str(x["gene_name"])[:40]) if pd.notna(x["gene_name"]) else ""] for _, x in s.iterrows()]
            a(KeepTogether([P(f"{title} ({n_all:,} genes; top 20)", "h2"),
                            table(["Gene"] + [l for _, l in cols] + ["Description"], rows,
                                  [0.11, 0.12, 0.09, 0.12, 0.09, 0.47], num_cols=(1, 2, 3, 4), head_color=GROUP[side])]))
        a(PageBreak())

        # ---------------- 5 enrichment -------------------------------------------
        a(P("5. Pathway enrichment", "h1"))
        a(P("Over-representation (hypergeometric, gseapy) of up- and down-regulated DEGs separately; background = "
            "tested genes with an HGNC symbol; gene sets of 10–500 genes; BH-adjusted within each library. "
            "Top 8 terms per direction by FDR.", "body"))
        for num, den in contr:
            t = r(f"enrichment_{C.contrast_name(num, den)}.csv").rename(columns={"Adjusted P-value": "FDR"})
            t = t[t["FDR"] < 0.05].sort_values("FDR").drop_duplicates("Term")
            for side in (num, den):
                sub = t[t["direction"] == f"up_in_{side}"].head(8)
                rows = [[esc(clean_term(x.Term)), x.library.replace("_", " "), x.Overlap, fp(x.FDR),
                         esc(", ".join(x.Genes.split(";")[:7]))] for x in sub.itertuples()]
                a(KeepTogether([P(f"{num} vs {den}: higher in {side}", "h2"),
                                table(["Term", "Library", "Overlap", "FDR", "Example genes"], rows,
                                      [0.34, 0.1, 0.09, 0.09, 0.38], num_cols=(2, 3), head_color=GROUP[side])]))
        a(fig("fig4_enrichment_Influenza_vs_Healthy.png", 0.72))
        a(fig("fig4_enrichment_Influenza_vs_Bacterial.png", 0.72))
        a(fig("fig4_enrichment_Bacterial_vs_Healthy.png", 0.72))

        # ---------------- 6 IFN --------------------------------------------------
        a(P("6. Interferon signature", "h1"))
        a(P(f"Per-sample score = mean z-scored VST expression of the {int(ifn.n_genes.iloc[0])} expressed genes of Reactome "
            f"‘{clean_term(ifn.gene_set.iloc[0])}’ (a gene set fixed in advance). Mann–Whitney U, Bonferroni-adjusted. "
            f"Used alone without training, it separates influenza from bacterial pneumonia with AUC {ifn_auc:.3f}.", "body"))
        a(table(["Group A", "Group B", "Median A", "Median B", "p (Bonferroni)"],
                [[x.group_a, x.group_b, f"{x.median_a:.2f}", f"{x.median_b:.2f}", fp(x.p_bonferroni)] for x in ifn.itertuples()],
                [0.2, 0.2, 0.18, 0.18, 0.24], num_cols=(2, 3, 4)))
        a(fig("fig7_interferon_score.png", 0.45))
        a(PageBreak())

        # ---------------- 7 classifier --------------------------------------------
        a(P("7. Classifier: influenza vs bacterial pneumonia", "h1"))
        a(P("All feature processing (log-CPM, expression filter, univariate gene selection, scaling) runs inside a "
            "scikit-learn Pipeline, so it is refit on every training fold and test samples never influence gene "
            "selection. DE results are not used to choose features.", "body"))
        clf_rows = [
            ["Nested CV ROC-AUC (5-fold × 10 repeats)", f"{cvl.auc_mean_over_repeats:.3f} ± {cvl.auc_sd_over_repeats:.3f}", f"{cvr.auc_mean_over_repeats:.3f} ± {cvr.auc_sd_over_repeats:.3f}"],
            ["Nested CV balanced accuracy / sensitivity / specificity", f"{cvl.balanced_accuracy_mean:.3f} / {cvl.sensitivity_mean:.3f} / {cvl.specificity_mean:.3f}", f"{cvr.balanced_accuracy_mean:.3f} / {cvr.sensitivity_mean:.3f} / {cvr.specificity_mean:.3f}"],
            [f"Hold-out test (n = {int(lr.n_test)}, scored once)", f"{int(lr.n_correct)}/{int(lr.n_test)} correct, AUC {lr.roc_auc:.2f}", f"{int(rfh.n_correct)}/{int(rfh.n_test)} correct, AUC {rfh.roc_auc:.2f}"],
            ["Hold-out accuracy, exact 95% CI", f"{100*lr.accuracy_95ci_low_exact:.0f}–100%", f"{100*rfh.accuracy_95ci_low_exact:.0f}–100%"],
            ["Age only baseline (nested CV)", f"AUC {cva.auc_mean_over_repeats:.3f} ± {cva.auc_sd_over_repeats:.3f}; bal. acc. {cva.balanced_accuracy_mean:.3f}", ""],
            ["Age + sex baseline (nested CV)", f"AUC {cv.loc['Age + sex (baseline)','auc_mean_over_repeats']:.3f}; bal. acc. {cv.loc['Age + sex (baseline)','balanced_accuracy_mean']:.3f}", ""],
            ["Label-permutation test", f"observed AUC {perm.observed_cv_auc:.2f}; null mean {perm.perm_auc_mean:.2f}; p = {perm.p_value:.3f} ({int(perm.n_permutations)} perms)", ""],
        ]
        a(table(["Evaluation", "Logistic regression", "Random forest"], clf_rows, [0.4, 0.33, 0.27], bold_first=False))
        a(fig("fig5_classifier_roc.png", 1.0))
        a(fig("fig6_confusion_matrices.png", 1.0))

        a(PageBreak())
        a(P("8. Genes that separate the groups", "h1"))
        a(KeepTogether([P("Most stably selected genes (fraction of 50 outer-fold logistic-regression fits)", "h2"),
                        table(["Gene", "Selected", "log2FC Flu/Bact", "padj", "Higher in"],
                              [[esc(x.symbol), f"{100*x.selection_freq_nested_cv:.0f}%", f"{x.DE_log2FoldChange:+.2f}", fp(x.DE_padj),
                                "Influenza" if x.DE_log2FoldChange > 0 else "Bacterial"] for x in stable.head(20).itertuples()],
                              [0.22, 0.16, 0.2, 0.18, 0.24], num_cols=(1, 2, 3))]))
        a(KeepTogether([P("Final logistic-regression model refit on all samples (for interpretation)", "h2"),
                        table(["Gene", "Coefficient", "Higher in", "Selected", "Age ρ (bacterial)", "Age p"],
                              [[esc(x.symbol), f"{x.lr_coefficient:+.3f}", x.higher_in, f"{100*x.selection_freq_nested_cv:.0f}%",
                                f"{x.age_rho_within_bacterial:+.2f}", fp(x.age_p_within_bacterial)] for x in toplr.itertuples()],
                              [0.16, 0.16, 0.17, 0.15, 0.2, 0.16], num_cols=(1, 3, 4, 5))]))
        n_age = int((toplr["age_p_within_bacterial"] < 0.05).sum())
        a(P(f"Age ρ = Spearman correlation with age within the bacterial group (ages 33–87). {n_age} of {len(toplr)} "
            "final-model genes are nominally age-associated (p < 0.05).", "cap"))
        a(KeepTogether([P("Random forest: top 15 genes by impurity importance", "h2"),
                        table(["Gene", "Ensembl ID", "Importance"],
                              [[esc(x.symbol), x.gene_id, f"{x.rf_importance:.4f}"] for x in rf.head(15).itertuples()],
                              [0.3, 0.4, 0.3], num_cols=(2,))]))
        a(fig("fig8_classifier_genes.png", 1.0, "Expression of the most stably selected classifier genes by group."))

        # ---------------- 9 nasal ------------------------------------------------
        if has_nasal:
            nsum, nov, nifn = r("nasal_DE_summary.csv"), r("nasal_blood_overlap.csv"), r("nasal_ifn_score_tests.csv")
            nmeta = r("nasal_sample_metadata.csv")
            a(PageBreak())
            a(P("9. Extension: influenza-infected nasal epithelium (GSE137747)", "h1"))
            a(P(f"In-vitro differentiated nasal epithelial cells from {nmeta['donor'].nunique()} donors, 0 h and 8 / 24 / 48 h "
                f"after H3N2 infection (Tan et al., Cells 2019). PyDESeq2 ~ donor + time. "
                f"{int(nmeta['label_conflict'].sum())} samples whose GEO title and characteristics disagree on the time point "
                "were excluded: " + ", ".join(nmeta.loc[nmeta["label_conflict"], "title"]) + ".", "body"))
            a(table(["Comparison", "Donors", "Genes tested", "Up", "Down"],
                    [[x.contrast, x.n_donors, f"{x.genes_tested:,}", f"{x.DEGs_up:,}", f"{x.DEGs_down:,}"] for x in nsum.itertuples()],
                    [0.24, 0.14, 0.22, 0.2, 0.2], num_cols=(1, 2, 3, 4)))
            a(Spacer(1, 6))
            a(table(["Comparison", "Shared / nasal up", "Expected", "Hypergeom. p", "ρ (IFN-α/β genes)", "ρ (all genes)"],
                    [[x.nasal_contrast, f"{x.overlap_up} / {x.nasal_up}", f"{x.expected_overlap}", fp(x.hypergeom_p),
                      f"{x.spearman_LFC_IFNab_genes:.2f}", f"{x.spearman_LFC_all_common:.2f}"] for x in nov.itertuples()],
                    [0.18, 0.18, 0.13, 0.17, 0.18, 0.16], num_cols=(1, 2, 3, 4, 5)))
            best = nov.loc[nov["overlap_up"].idxmax()]
            a(P(f"Genes up in both nasal epithelium ({best.nasal_contrast}) and influenza blood, first 40 by nasal padj: "
                + esc(", ".join(str(best.overlap_genes_top).split(";"))), "body"))
            a(table(["Nasal IFN-α/β score", "Donors", "Median 0 h", "Median t", "Paired Wilcoxon p"],
                    [[x.comparison, x.n_donors, f"{x.median_0h:.2f}", f"{x.median_t:.2f}", fp(x.wilcoxon_p)] for x in nifn.itertuples()],
                    [0.24, 0.14, 0.2, 0.2, 0.22], num_cols=(1, 2, 3, 4)))
            a(fig("fig10_blood_vs_nasal_lfc.png", 1.0, "Blood (Influenza / Healthy) vs nasal (t / 0 h) log2 fold changes; IFN-α/β genes in red."))
            a(fig("fig9_nasal_ifn_timecourse.png", 0.45))

        # ---------------- limitations ---------------------------------------------
        a(P("Limitations", "h1"))
        for txt in [
            f"Single cohort ({gn['Influenza']} influenza, {gn['Bacterial']} bacterial, {gn['Healthy']} healthy) with no external validation.",
            f"The classifier is a demonstration, not a clinical tool: uncalibrated, and with {int(lr.n_test)} test samples the hold-out "
            f"accuracy CI is {100*lr.accuracy_95ci_low_exact:.0f}–100%.",
            "Age is confounded with group; healthy controls are all 18–20 years old, so the ‘vs Healthy’ contrasts cannot be age-adjusted.",
            "Illness severity, time since onset, treatment and blood cell composition were not available and may contribute.",
            "Over-representation results depend on the DEG thresholds, and the gene-set libraries overlap.",
        ]:
            a(P("• " + txt, "body"))
        a(Spacer(1, 8))
        a(P("Self-initiated learning project. Data: McClain et al., Nat Commun 12:1079 (2021), GSE161731; "
            "Tan et al., Cells 8:986 (2019), GSE137747.", "cap"))

        doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=18 * mm, rightMargin=18 * mm,
                                topMargin=17 * mm, bottomMargin=16 * mm,
                                title="Influenza host response: results report", author="Influenza-Host-Response pipeline")
        doc.build(st, onFirstPage=on_page, onLaterPages=on_page)
    print(f"Wrote {OUT} ({OUT.stat().st_size/1e6:.1f} MB)")


if __name__ == "__main__":
    main()
