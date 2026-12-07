"""Build the assignment report from the derived tables, figures and edited narrative."""

import argparse
import re
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor
from report_text import (
    disc1,
    disc_last,
    intro,
    methods,
    results_cohorts,
    results_de,
    results_heat,
    results_path,
    results_pca,
    results_survival,
    results_val,
)

base = Path(__file__).resolve().parents[1]
t = base / "results" / "tables"
figs = base / "results" / "figures"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--output",
    type=Path,
    default=base / "report" / "ERBB2_Gene_Expression_Report.docx",
    help="Target Word file. The default is inside the report directory.",
)
out = parser.parse_args().output
doc = Document()
sec = doc.sections[0]
sec.page_width = Cm(21)
sec.page_height = Cm(29.7)
sec.left_margin = sec.right_margin = Inches(0.94)
sec.top_margin = Inches(0.77)
sec.bottom_margin = Inches(0.78)
sec.header_distance = Inches(0.31)
sec.footer_distance = Inches(0.33)
width = float(sec.page_width - sec.left_margin - sec.right_margin) / 914400
styles = doc.styles
for sty in styles:
    if sty.type in (WD_STYLE_TYPE.PARAGRAPH, WD_STYLE_TYPE.CHARACTER):
        sty.font.name = "Times New Roman"
        rpr = sty.element.get_or_add_rPr()
        f = rpr.rFonts
        if f is not None:
            for att in ("asciiTheme", "hAnsiTheme", "eastAsiaTheme", "cstheme"):
                f.attrib.pop(qn("w:" + att), None)
            for att in ("ascii", "hAnsi", "eastAsia", "cs"):
                f.set(qn("w:" + att), "Times New Roman")
normal = styles["Normal"]
normal.font.size = Pt(12)
normal.font.color.rgb = RGBColor.from_string("182125")
normal.paragraph_format.line_spacing = 1.09
normal.paragraph_format.space_after = Pt(6)
normal.paragraph_format.widow_control = True
for k, size in [("Title", 19), ("Heading 1", 15), ("Heading 2", 13)]:
    st = styles[k]
    st.font.size = Pt(size)
    st.font.bold = True
    st.font.italic = False
    st.font.color.rgb = RGBColor.from_string("182125")
    pf = st.paragraph_format
    pf.space_before = Pt(8 if k != "Title" else 0)
    pf.space_after = Pt(4)
    pf.keep_with_next = True
    pf.line_spacing = 1.02
    for b in st.element.xpath("./w:pPr/w:pBdr"):
        b.getparent().remove(b)


def newstyle(name, sz, color="263439", before=0, after=5, italic=False, bold=False):
    st = styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
    st.base_style = normal
    st.font.name = "Times New Roman"
    st.font.size = Pt(sz)
    st.font.color.rgb = RGBColor.from_string(color)
    st.font.italic = italic
    st.font.bold = bold
    pf = st.paragraph_format
    pf.space_before = Pt(before)
    pf.space_after = Pt(after)
    pf.line_spacing = 1.03


for args in [
    ("Opening text", 12, "182125", 0, 4),
    ("Report caption", 10, "38474D", 2, 6),
    ("Table caption", 10.7, "202C30", 4, 4, False, True),
    ("Author line", 10.8, "3D4D54", 0, 8),
    ("Subtitle line", 13, "304C58", 0, 4),
    ("Report reference", 10.7, "202B2E", 0, 4),
    ("Table body", 10.5, "1D292D", 0, 0),
    ("Table heading", 10.3, "15292F", 0, 0, False, True),
    ("Running text", 9, "526368", 0, 0),
]:
    newstyle(*args)
styles["Report reference"].paragraph_format.left_indent = Inches(0.18)
styles["Report reference"].paragraph_format.first_line_indent = Inches(-0.18)
styles["Report reference"].paragraph_format.keep_together = True
styles["Table caption"].paragraph_format.keep_with_next = True


def para(text, style=None):
    return doc.add_paragraph(text, style=style)


new_page = False


def head(s, n=2):
    global new_page
    h = doc.add_heading(s, level=n)
    if new_page:
        h.paragraph_format.page_break_before = True
        new_page = False
    return h


def addparas(vals):
    for x in vals:
        para(x)


def page():
    global new_page
    new_page = True


def hyperlink(p, text, url):
    part = p.part
    rid = part.relate_to(url, RT.HYPERLINK, is_external=True)
    h = OxmlElement("w:hyperlink")
    h.set(qn("r:id"), rid)
    r = OxmlElement("w:r")
    rp = OxmlElement("w:rPr")
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "25586B")
    rp.append(color)
    line = OxmlElement("w:u")
    line.set(qn("w:val"), "single")
    rp.append(line)
    r.append(rp)
    node = OxmlElement("w:t")
    node.text = text
    r.append(node)
    h.append(r)
    p._p.append(h)


def field(p, instr):
    r = p.add_run()
    beg = OxmlElement("w:fldChar")
    beg.set(qn("w:fldCharType"), "begin")
    r._r.append(beg)
    c = OxmlElement("w:instrText")
    c.set(qn("xml:space"), "preserve")
    c.text = " " + instr + " "
    r._r.append(c)
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    r._r.append(end)


header = sec.header.paragraphs[0]
header.style = "Running text"
header.add_run("University College Dublin")
header.paragraph_format.tab_stops.add_tab_stop(Inches(width), WD_ALIGN_PARAGRAPH.RIGHT)
header.add_run("\tGene expression analysis and interpretation")
footer = sec.footer.paragraphs[0]
footer.style = "Running text"
footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
footer.add_run("Sanidhya Singh     ")
field(footer, "PAGE")


def image(name, caption, w=None):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(0)
    p.paragraph_format.line_spacing = 1.0
    p.paragraph_format.keep_with_next = True
    pic = p.add_run().add_picture(str(figs / name), width=Inches(w or width - 0.08))
    pic._inline.docPr.set("descr", caption)
    p = para("", "Report caption")
    parts = caption.split(". ", 1)
    p.add_run(parts[0] + ". ").bold = True
    p.add_run(parts[1])


def pval(x):
    return f"{x:.2e}"


def cell_text(p, s):
    if isinstance(s, str) and re.fullmatch(r"\d\.\d+e[-+]\d+", s):
        v, e = s.split("e")
        p.add_run(f"{v} × 10")
        q = p.add_run(str(int(e)).replace("-", "−"))
        q.font.superscript = True
    else:
        p.add_run(str(s))


def tab(title, labels, rows, widths, numeric=(), note=None, italics=()):
    para(title, "Table caption")
    table = doc.add_table(rows=0, cols=len(labels))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    for j, w in enumerate(widths):
        table.columns[j].width = Inches(w * width)
    pr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "bottom", "insideH", "left", "right", "insideV"):
        b = OxmlElement("w:" + edge)
        b.set(qn("w:val"), "single" if edge in ("top", "bottom", "insideH") else "nil")
        b.set(qn("w:sz"), "4")
        b.set(qn("w:color"), "CDD7DA")
        borders.append(b)
    pr.append(borders)
    mar = OxmlElement("w:tblCellMar")
    for tag, num in [("left", 65), ("right", 65), ("top", 30), ("bottom", 30)]:
        el = OxmlElement("w:" + tag)
        el.set(qn("w:w"), str(num))
        el.set(qn("w:type"), "dxa")
        mar.append(el)
    pr.append(mar)
    for i, vals in enumerate([labels] + list(rows)):
        row = table.add_row()
        trpr = row._tr.get_or_add_trPr()
        trpr.append(OxmlElement("w:cantSplit"))
        if i == 0:
            trpr.append(OxmlElement("w:tblHeader"))
        for j, s in enumerate(vals):
            c = row.cells[j]
            c.width = Inches(width * widths[j])
            c.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            if i == 0 or i % 2 == 0:
                sh = OxmlElement("w:shd")
                sh.set(qn("w:fill"), "DFEAEC" if i == 0 else "F5F8F8")
                c._tc.get_or_add_tcPr().append(sh)
            p = c.paragraphs[0]
            p.style = "Table heading" if i == 0 else "Table body"
            p.alignment = (
                WD_ALIGN_PARAGRAPH.RIGHT if j in numeric else WD_ALIGN_PARAGRAPH.LEFT
            )
            if i == 0:
                p.paragraph_format.keep_with_next = True
            cell_text(p, s)
            if i and j in italics:
                for r in p.runs:
                    r.italic = True
    if note:
        para(note, "Report caption")


doc.core_properties.title = "ERBB2 copy number and breast tumour expression"
doc.core_properties.author = "Sanidhya Singh"
doc.core_properties.subject = (
    "Assignment 2 — Gene expression analysis and interpretation"
)
doc.add_heading("ERBB2 copy number and breast tumour expression", 0)
para("TCGA discovery and independent METABRIC validation", "Subtitle line")
para(
    "Sanidhya Singh, MSc AI in Medicine and Medical Research, University College Dublin",
    "Author line",
)
styles["Opening text"].paragraph_format.line_spacing = 1.0
head("Introduction", 1)
for s in intro:
    para(s, "Opening text")
head("Methods", 1)
for s in methods:
    para(s, "Opening text")
page()
head("Results", 1)
head("Matched cohorts")
addparas(results_cohorts)
cohort_counts = []
for cohort in ("TCGA", "METABRIC"):
    freq = pd.read_csv(t / f"{cohort.lower()}_cna_counts.tsv", sep="\t").set_index(
        "cna"
    )["n"]
    cohort_counts.append(
        [
            cohort,
            *(f"{freq.loc[level]:,}" for level in (-1, 0, 1, 2)),
            f"{freq.sum():,}",
        ]
    )
tab(
    "Table 1. ERBB2 copy-number calls among analysable primary tumours",
    ["Cohort", "Loss (−1)", "Neutral (0)", "Gain (+1)", "High (+2)", "Total"],
    cohort_counts,
    [0.24, 0.145, 0.16, 0.15, 0.15, 0.155],
    range(1, 6),
    "There were no −2 calls in either matched cohort. Only observed copy-number calls were classified.",
)
head("Differential expression")
para(results_de[0])
top = pd.read_csv(t / "top10_signed_log2fc.tsv", sep="\t")
locations = pd.read_csv(t / "gene_locations.tsv", sep="\t")
chromosomes = (
    locations.loc[locations["list"] == "top10_by_fold_change"]
    .set_index("gene")["chrom"]
    .str.removeprefix("chr")
)
rows = [
    [
        str(i + 1),
        r.gene,
        chromosomes.loc[r.gene],
        f"{r.log2FoldChange:.2f}",
        f"{2**r.log2FoldChange:.2f}",
        pval(r.padj),
    ]
    for i, r in top.iterrows()
]
tab(
    "Table 2. Ten significant genes ranked by descending expression fold change",
    ["Rank", "Gene", "Chr.", "Log₂ FC", "Fold change", "Adjusted P"],
    rows,
    [0.09, 0.20, 0.10, 0.17, 0.19, 0.25],
    (0, 2, 3, 4, 5),
    note="Fold change is the fitted expression ratio for amplified versus non-amplified tumours. Adjusted P values use Benjamini–Hochberg correction.",
    italics=(1,),
)
para(results_de[1])
page()
head("Principal component analysis", 2)
para(results_pca[0])
image(
    "01_pca.png",
    "Figure 1. PCA of 1,067 TCGA primary tumours using the 500 genes with highest VST variance. Each point is one tumour. The percentages refer to variance across these 500 genes.",
)
head("Pathway enrichment")
para(results_path[0])
path = pd.read_csv(t / "hallmark_all_significant.tsv", sep="\t")
sel = [
    ("E2F targets", "HALLMARK_E2F_TARGETS", "up"),
    ("G2/M checkpoint", "HALLMARK_G2M_CHECKPOINT", "up"),
    ("mTORC1 signalling", "HALLMARK_MTORC1_SIGNALING", "up"),
    ("Allograft rejection", "HALLMARK_ALLOGRAFT_REJECTION", "down"),
    ("TNFα via NF-κB", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "down"),
    ("IL-6/JAK/STAT3", "HALLMARK_IL6_JAK_STAT3_SIGNALING", "down"),
]
rows = []
for nm, key, d in sel:
    r = path[(path.term == key) & (path.direction == d)].iloc[0]
    rows.append(
        [
            nm,
            d.capitalize(),
            f"{r.overlap}/{r.set_size}",
            f"{r.enrichment:.2f}",
            pval(r.q),
        ]
    )
tab(
    "Table 3. Three most significant Hallmark sets in each direction",
    ["Hallmark set", "Direction", "Hits / eligible", "Enrichment", "Adjusted P"],
    rows,
    [0.31, 0.14, 0.17, 0.16, 0.22],
    (2, 3, 4),
    note="Enrichment is observed overlap divided by expected overlap. Adjusted P values cover 100 tests across both directions.",
)
para(results_path[1])
page()
head("Expression heatmap")
para(results_heat[0])
image(
    "02_heatmap.png",
    "Figure 2. All 1,067 tumours, clustered with average linkage and Euclidean distance using the 30 genes with the smallest adjusted P values. Colours are row-standardised VST values clipped at ±2.5 for display. The strip gives the observed CNA call.",
    w=width - 0.12,
)
head("Overall survival")
addparas(results_survival)
page()
head("Independent validation in METABRIC")
para(results_val[0])
vt = pd.read_csv(t / "validation_tests.tsv", sep="\t")
rows = []
for name, lab in [("ERBB2", "ERBB2"), ("GRB7", "GRB7"), ("E2F", "E2F score")]:
    a = vt[(vt.feature == name) & (vt.cohort == "TCGA")].iloc[0]
    b = vt[(vt.feature == name) & (vt.cohort == "METABRIC")].iloc[0]
    rows.append(
        [
            lab,
            f"{a.difference:.2f} ({a.lower:.2f}–{a.upper:.2f})",
            f"{b.difference:.2f} ({b.lower:.2f}–{b.upper:.2f})",
            pval(b.p_holm),
        ]
    )
tab(
    "Table 4. Mean expression differences across cohorts",
    ["Endpoint", "TCGA Δ (95% CI)", "METABRIC Δ (95% CI)", "METABRIC Holm P"],
    rows,
    [0.16, 0.265, 0.29, 0.285],
    (1, 2, 3),
    note="Δ is amplified minus non-amplified. Gene values use VST units in TCGA and log₂ array intensity in METABRIC. E2F uses a mean of gene-wise z-scores. Confidence intervals are nominal Welch intervals.",
)
image(
    "03_validation_dose.png",
    "Figure 3. ERBB2 expression by copy-number level in each cohort. Boxes show the median and interquartile range. Whiskers extend to observations within 1.5 interquartile ranges of the box. Dots show more extreme values.",
)
para(results_val[1])
head("Cohort differences")
para(
    "High amplification (+2) accounted for 63.4% of the METABRIC positive group and 37.2% of the TCGA positive group. In TCGA, only 62 of 300 CNA-positive tumours with an intrinsic subtype annotation were classified as HER2-enriched. The others included 113 luminal A and 93 luminal B tumours. The same binary CNA label thus covers tumours with different transcriptomic profiles."
)
page()
head("Discussion", 1)
addparas(disc1 + disc_last)
head("GenAI use declaration", 1)
para(
    "OpenAI ChatGPT (Codex) was used to locate literature, write and execute the analysis code, generate the tables and figures, and draft and edit this report. Numerical results were calculated from the public datasets. The module’s official declaration form will be completed separately."
)
page()
head("References", 1)
refs = [
    (
        "Berns, K., Horlings, H.M., Hennessy, B.T. et al.",
        2007,
        "A functional genetic approach identifies the PI3K pathway as a major determinant of trastuzumab resistance in breast cancer",
        "Cancer Cell",
        "12(4), pp. 395–402",
        "10.1016/j.ccr.2007.08.030",
    ),
    (
        "Cancer Genome Atlas Network",
        2012,
        "Comprehensive molecular portraits of human breast tumours",
        "Nature",
        "490, pp. 61–70",
        "10.1038/nature11412",
    ),
    (
        "Curtis, C., Shah, S.P., Chin, S.-F. et al.",
        2012,
        "The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups",
        "Nature",
        "486, pp. 346–352",
        "10.1038/nature10983",
    ),
    (
        "Early Breast Cancer Trialists’ Collaborative Group (EBCTCG)",
        2021,
        "Trastuzumab for early-stage, HER2-positive breast cancer: a meta-analysis of 13 864 women in seven randomised trials",
        "The Lancet Oncology",
        "22(8), pp. 1139–1150",
        "10.1016/S1470-2045(21)00288-6",
    ),
    (
        "Gao, J., Aksoy, B.A., Dogrusoz, U. et al.",
        2013,
        "Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal",
        "Science Signaling",
        "6(269), pl1",
        "10.1126/scisignal.2004088",
    ),
    (
        "Goldman, M.J., Craft, B., Hastie, M. et al.",
        2020,
        "Visualizing and interpreting cancer genomics data via the Xena platform",
        "Nature Biotechnology",
        "38, pp. 675–678",
        "10.1038/s41587-020-0546-8",
    ),
    (
        "Liberzon, A., Birger, C., Thorvaldsdóttir, H. et al.",
        2015,
        "The Molecular Signatures Database (MSigDB) hallmark gene set collection",
        "Cell Systems",
        "1(6), pp. 417–425",
        "10.1016/j.cels.2015.12.004",
    ),
    (
        "Liu, J., Lichtenberg, T., Hoadley, K.A. et al.",
        2018,
        "An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics",
        "Cell",
        "173(2), pp. 400–416.e11",
        "10.1016/j.cell.2018.02.052",
    ),
    (
        "Love, M.I., Huber, W. and Anders, S.",
        2014,
        "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2",
        "Genome Biology",
        "15, 550",
        "10.1186/s13059-014-0550-8",
    ),
    (
        "Moasser, M.M.",
        2007,
        "The oncogene HER2: its signaling and transforming functions and its role in human cancer pathogenesis",
        "Oncogene",
        "26(45), pp. 6469–6487",
        "10.1038/sj.onc.1210477",
    ),
    (
        "Ritchie, M.E., Phipson, B., Wu, D. et al.",
        2015,
        "limma powers differential expression analyses for RNA-sequencing and microarray studies",
        "Nucleic Acids Research",
        "43(7), e47",
        "10.1093/nar/gkv007",
    ),
    (
        "Simon, N., Friedman, J., Hastie, T. and Tibshirani, R.",
        2011,
        "Regularization paths for Cox’s proportional hazards model via coordinate descent",
        "Journal of Statistical Software",
        "39(5), pp. 1–13",
        "10.18637/jss.v039.i05",
    ),
    (
        "Slamon, D.J., Clark, G.M., Wong, S.G. et al.",
        1987,
        "Human breast cancer: correlation of relapse and survival with amplification of the HER-2/neu oncogene",
        "Science",
        "235(4785), pp. 177–182",
        "10.1126/science.3798106",
    ),
    (
        "Staaf, J., Jönsson, G., Ringnér, M. et al.",
        2010,
        "High-resolution genomic and expression analyses of copy number alterations in HER2-amplified breast cancer",
        "Breast Cancer Research",
        "12, R25",
        "10.1186/bcr2568",
    ),
    (
        "Wolff, A.C., Somerfield, M.R., Dowsett, M. et al.",
        2023,
        "Human epidermal growth factor receptor 2 testing in breast cancer: ASCO–College of American Pathologists guideline update",
        "Journal of Clinical Oncology",
        "41(22), pp. 3867–3872",
        "10.1200/JCO.22.02864",
    ),
]
for au, yr, title, journal, vol, doi in refs:
    p = para("", "Report reference")
    p.add_run(f"{au} ({yr}) ‘{title}’, ")
    p.add_run(journal).italic = True
    p.add_run(", " + vol + ". ")
    hyperlink(p, "doi.org/" + doi, "https://doi.org/" + doi)
head("Study data", 2)
p = para("", "Report reference")
hyperlink(
    p,
    "TCGA Breast Invasive Carcinoma, PanCancer Atlas (2018)",
    "https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018",
)
p.add_run(" and ")
hyperlink(
    p,
    "Breast Cancer, METABRIC",
    "https://www.cbioportal.org/study/summary?id=brca_metabric",
)
p.add_run(". cBioPortal study records, accessed 7 December 2026.")
head("GitHub repository", 2)
p = doc.add_paragraph()
url = "https://github.com/Zephyrusgodofwind/erbb2-breast-cancer-expression"
hyperlink(p, url, url)
p.add_run(" (private).")
out.parent.mkdir(exist_ok=True, parents=True)
doc.save(out)
print(f"Report written to {out}")
