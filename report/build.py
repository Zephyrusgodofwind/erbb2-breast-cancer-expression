"""Build the ANAT40040 report. Run python build.py --help for options.

From this directory, run "python build.py" to create build/main.pdf.
Use "python build.py --word" to also create build/main.docx. The report
folder alone is sufficient for these commands. To update the exhibits, use
"python build.py --refresh" in a checkout of the full analysis repository
or pass --tables with the directory containing the derived TSV files.

PDF builds need Python 3.10+ and pdfLaTeX. The committed TeX files also
compile directly without Python. --refresh and --check use the repository's
analysis dependencies. --word additionally uses python-docx 1.2.0 and pdftocairo (Poppler).
"""
from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parent
COHORTS = ("TCGA", "METABRIC")
LEVELS = (-1, 0, 1, 2)
CALLS = (r"\(-1\)", "0", "+1", "+2")
COLORS = ("loss", "neutral", "gain", "high")
BANNER = "% Generated from results/tables by build.py --refresh. Edit the generator to change the design."


def gene(name):
    if not re.fullmatch(r"[a-zA-Z0-9.-]+", name):
        raise ValueError(f"Unexpected gene symbol {name!r}")
    return r"\textit{" + name + "}"


def probability(value):
    mantissa, power = f"{value:.2e}".split("e")
    return rf"\({mantissa} \times 10^{{{int(power)}}}\)"


def number(value, digits=2):
    return f"{value:.{digits}f}".replace("-", r"\(-\)")


def interval(row, field="difference", digits=2):
    vals = [number(getattr(row, k), digits) for k in (field, "lower", "upper")]
    return "{} ({} to {})".format(*vals)


def table(alignment, header, rows):
    """Use one row per line so both LaTeX and the Word exporter can read it."""
    assert all(len(r) == len(header) == len(alignment) for r in rows)
    spec = r"@{\extracolsep{\fill}}" + alignment + r"@{}"
    lines = [BANNER, r"\begin{tabular*}{\linewidth}{" + spec + "}", r"\toprule",
             " & ".join(r"\textbf{" + v + "}" for v in header) + r" \\", r"\midrule"]
    lines.extend(" & ".join(r) + r" \\" for r in rows)
    return "\n".join(lines + [r"\bottomrule", r"\end{tabular*}", ""])


def tables(data):
    profile = data("clinical_profile").query("group == 'all'").set_index("cohort").loc[list(COHORTS)]
    calls = [data(co.lower() + "_cna_counts").set_index("cna").n for co in COHORTS]
    assert all(c.loc[-2] == 0 and c.sum() == n for c, n in zip(calls, profile.n))

    def counts(row, columns):
        return " / ".join(str(int(row[col])) for col in columns)

    demo = [
        ["Primary tumours", *[f"{n:,}" for n in profile.n]],
        ["Age in years, median (IQR)",
         *[f"{r.age_median:.1f} ({r.age_q1:.1f}--{r.age_q3:.1f})" for r in profile.itertuples()]],
        ["Female / male", *[f"{r.female:,} / {r.male:,}" for r in profile.itertuples()]],
        ["Stage 0 / I / II / III / IV / unknown",
         *[counts(row, [f"stage_{k}" for k in (0, 1, 2, 3, 4, "unknown")]) for _, row in profile.iterrows()]],
        ["Grade 1 / 2 / 3 / unknown",
         *["Unavailable" if row.grade_unknown == row.n else
           counts(row, ["grade_1", "grade_2", "grade_3", "grade_unknown"]) for _, row in profile.iterrows()]],
        [r"Loss (\(-1\)) / neutral (0)", *[f"{c.loc[-1]:,} / {c.loc[0]:,}" for c in calls]],
        ["Gain (+1) / high amplification (+2)", *[f"{c.loc[1]:,} / {c.loc[2]:,}" for c in calls]],
        ["Amplified / non-amplified", *[f"{c.loc[1]+c.loc[2]:,} / {c.loc[-1]+c.loc[0]:,}" for c in calls]],
    ]
    yield "cohorts", table("lrr", ["Characteristic", *COHORTS], demo)

    top = data("top10_signed_log2fc")
    loc = data("gene_locations").query("list == 'top10_by_fold_change'").set_index("gene").chrom
    assert len(top) == 10 and top.gene.is_unique
    expr = [[str(i), gene(q.gene), loc[q.gene].removeprefix("chr"), f"{q.baseMean:,.1f}",
             number(q.log2FoldChange), number(2**q.log2FoldChange), probability(q.padj)]
            for i, q in enumerate(top.itertuples(), 1)]
    yield "expression", table("rlrrrrr", ["Rank", "Gene", "Chr.", "Mean count",
                                         r"Log\(_2\) FC", "FC", "Adjusted P"], expr)

    paths = data("hallmark_all_significant")
    names = {"E2F_TARGETS": "E2F targets", "G2M_CHECKPOINT": "G2/M checkpoint",
             "MTORC1_SIGNALING": "mTORC1 signalling", "ALLOGRAFT_REJECTION": "Allograft rejection",
             "TNFA_SIGNALING_VIA_NFKB": r"TNF\(\alpha\) via NF-\(\kappa\)B",
             "IL6_JAK_STAT3_SIGNALING": "IL-6/JAK/STAT3"}
    sets = []
    for direction, label in [("up", "Higher"), ("down", "Lower")]:
        for q in paths[paths.direction == direction].nsmallest(3, "q").itertuples():
            sets.append([names[q.term.removeprefix("HALLMARK_")], label, f"{q.overlap}/{q.set_size}",
                         number(q.enrichment), probability(q.q)])
    yield "hallmarks", table("llrrr", ["Hallmark set", "Expression", "Hits / eligible",
                                       "Enrichment", "Adjusted P"], sets)

    tests = data("validation_tests").set_index(["cohort", "feature"])
    rows = []
    for key in ("ERBB2", "GRB7", "E2F"):
        a, b = [tests.loc[(co, key)] for co in COHORTS]
        rows.append(["E2F score" if key == "E2F" else gene(key), interval(a), interval(b), probability(b.p_holm)])
    yield "validation", table("lrrr", ["Endpoint", r"TCGA \(\Delta\) (95\% CI)",
                                        r"METABRIC \(\Delta\) (95\% CI)", "METABRIC Holm P"], rows)

    mix = data("case_mix_sensitivity").query("feature == 'E2F'")
    labels = {">0 vs <=0": r"\(>0\) vs \(\leq 0\)", "-1 vs 0": r"\(-1\) vs 0"}
    rows = [[q.cohort, labels[q.contrast], f"{q.n:,}", number(q.unadjusted, 3), interval(q, "adjusted", 3)]
            for co in COHORTS for q in mix[mix.cohort == co].itertuples()]
    yield "adjustment", table("llrrr", ["Cohort", "Contrast", "Patients", r"Crude \(\Delta\)",
                                        r"Adjusted \(\Delta\) (95\% CI)"], rows)

    coef = list(data("cox_coefficients_lambda.min").sort_values("beta").itertuples())
    assert len(coef) == 10
    rows = [[s for q in pair for s in [gene(q.gene), number(q.beta, 4), number(q.HR_per_VST_unit, 3)]]
            for pair in zip(coef[:5], coef[5:])]
    yield "coefficients", table("lrrlrr", ["Gene", r"\(\beta\)", r"exp(\(\beta\))"] * 2, rows)


class Drawing:
    """Small TikZ writer. Actual drawing commands, labels and data are saved as TeX."""
    def __init__(self, height):
        self.lines = [BANNER, r"\begin{tikzpicture}[panel]",
                      rf"\path[use as bounding box] (0,0) rectangle (461,{height});"]

    def add(self, s):
        self.lines.append(s)

    def label(self, x, y, label, style=""):
        self.add(rf"\node[{style}] at ({x:.2f},{y:.2f}) {{{label}}};")

    def line(self, x1, y1, x2, y2, style="guide"):
        self.add(rf"\draw[{style}] ({x1:.2f},{y1:.2f}) -- ({x2:.2f},{y2:.2f});")

    def axes(self, rect, ticks, ymap, unit=None):
        x, y, w, h = rect
        for tick in ticks:
            yt = ymap(tick)
            self.line(x, yt, x+w, yt)
            label = str(tick).replace("-", r"\(-\)")
            self.label(x-4, yt, label, "minor,anchor=east")
        self.add(rf"\draw[frame] ({x},{y+h}) -- ({x},{y}) -- ({x+w},{y});")
        if unit:
            self.label(x-27, y+h/2, unit, "rotate=90")

    def tex(self):
        return "\n".join(self.lines + [r"\end{tikzpicture}", ""])


def scale(lo, hi, start, span):
    return lambda v: start + span * (v-lo) / (hi-lo)


def pca(data):
    d = data("pca_scores").sample(frac=1, random_state=41040)
    v = data("pca_summary").set_index("PC").percent
    assert d.SAMPLE_ID.is_unique and len(d) == 1067
    assert d.PC1.between(-36, 57).all() and d.PC2.between(-38, 38).all()
    g = Drawing(202)
    palettes = [{"nonpositive": "blue", "positive": "rust"},
                {"BRCA_LumA": "pine", "BRCA_LumB": "purple", "BRCA_Basal": "rust",
                 "BRCA_Her2": "navy", "BRCA_Normal": "ochre", "Missing": "unknownsubtype"}]
    for i, key in enumerate(("group", "subtype")):
        x, y, w, h = 32 + 226*i, 56, 193, 124
        fx, fy = scale(-36, 57, x, w), scale(-38, 38, y, h)
        g.label(x, 194, [r"A\quad \textit{ERBB2} copy number", r"B\quad Intrinsic subtype"][i],
                "paneltitle,anchor=west")
        for tick in (-20, 0, 20, 40):
            g.line(fx(tick), y, fx(tick), y+h)
            g.label(fx(tick), y-8, str(tick).replace("-", r"\(-\)"), "minor")
        g.axes((x,y,w,h), [-30,-15,0,15,30], fy)
        g.label(x+w/2, 35, rf"PC1 ({v.PC1:.1f}\%)")
        if i == 0:
            g.label(5, y+h/2, rf"PC2 ({v.PC2:.1f}\%)", "rotate=90")
        colors = [palettes[i][s] for s in d[key].fillna("Missing")]
        g.add("% One mark per tumour in the same seeded order for both panels.")
        for a,b,col in zip(d.PC1, d.PC2, colors):
            g.add(rf"\fill[{col},opacity=.68] ({fx(a):.3f},{fy(b):.3f}) circle[radius=1.23bp];")
    for j,(key, col) in enumerate(palettes[0].items()):
        call = [r"\(\leq 0\)", r"\(>0\)"][j]
        g.add(rf"\keydot{{79}}{{{19-12*j}}}{{{col}}}{{CNA {call} (n = {(d.group == key).sum()})}}")
    names = ["Luminal A","Luminal B","Basal-like","HER2-enriched","Normal-like","Missing"]
    for k,(label,col) in enumerate(zip(names,palettes[1].values())):
        g.add(rf"\keydot{{{[250,328,399][k%3]}}}{{{19-12*(k//3)}}}{{{col}}}{{{label}}}")
    return g.tex()


def heatmap(data):
    import numpy as np
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.stats import zscore

    mat = data("heatmap_vst").set_index("gene")
    assert mat.index.is_unique and mat.columns.is_unique and mat.shape == (30, 1067)
    values = zscore(mat.to_numpy(), axis=1, ddof=1)
    rows = leaves_list(linkage(values, method="average", metric="euclidean"))
    cols = leaves_list(linkage(values.T, method="average", metric="euclidean"))
    order = mat.columns[cols]
    archived = data("heatmap_sample_order").sort_values("position")
    if order.tolist() != archived.SAMPLE_ID.tolist():
        raise ValueError("Recomputed sample order differs from heatmap_sample_order.tsv")
    calls = data("pca_scores").set_index("SAMPLE_ID").loc[order, "cna"]
    g = Drawing(309)
    for x, col, label in zip((72,150,242,325), COLORS,
                             [r"\(-1\) loss", "0 neutral", "+1 gain", "+2 high amplification"]):
        g.add(rf"\keyblock{{{x}}}{{300}}{{{col}}}{{{label}}}")
    # Symmetric 61-step colour map. Only display colours are clipped.
    keys = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz012345678"
    anchors = np.array([[37,87,129], [142,190,208], [248,246,240], [229,163,119], [166,63,52]])
    rgb = np.array([np.interp(np.linspace(0,4,len(keys)), np.arange(5), channel) for channel in anchors.T]).T
    g.add("% Each character in a row is one column in heatmap_sample_order.tsv.")
    g.add("% Colours A through 8 encode -2.5 through +2.5 in steps of 1/12.")
    for key, triplet in zip(keys, rgb):
        color = "".join(f"{n:02X}" for n in np.rint(triplet).astype(int))
        g.add(rf"\heatcolour{{{key}}}{{{color}}}")
    for key, color in zip("!?:+", ("425E86","C5D5DA","E7A25B","9D3E2E")):
        g.add(rf"\heatcolour{{{key}}}{{{color}}}")
    strip = "".join(dict(zip(LEVELS,"!?:+"))[c] for c in calls)
    g.add(r"\heatrow{281}{\textup{CNA}}{" + strip + "}")
    for k,row in enumerate(rows):
        idx = np.rint((np.clip(values[row,cols], -2.5, 2.5)+2.5)*12).astype(int)
        code = "".join(keys[t] for t in idx)
        g.add(rf"\heatrow{{{273-(k+1)*8.2:.1f}}}{{{mat.index[row]}}}{{{code}}}")
    # Draw the legend with the same palette as the matrix.
    for i, triplet in enumerate(rgb):
        color = "".join(f"{n:02X}" for n in np.rint(triplet).astype(int))
        g.add(rf"\definecolor{{heatstep{i}}}{{HTML}}{{{color}}}")
        g.add(rf"\fill[heatstep{i}] ({134+i*4},16) rectangle ++(4.05,5);")
    for x,label in [(134,r"\(-2.5\)"),(256,"0"),(378,"+2.5")]:
        g.label(x,9,label,"minor")
    g.label(126,18.5,"Row z-score","anchor=east")
    return g.tex()


def dose(data):
    g = Drawing(251)
    means = data("copy_number_means").set_index(["cohort","feature","cna"])
    ranges = [[(12.7,18.3,[13,14,15,16,17,18]),(9.7,14.3,[10,11,12,13,14])],
              [(9.3,13.7,[10,11,12,13]),(6.3,10.3,[7,8,9,10])]]
    for j,title in enumerate([gene("ERBB2"),gene("GRB7"),"E2F score (mean z)"]):
        g.label(105+144*j,243,title,"paneltitle")
    for i,co in enumerate(COHORTS):
        for j,key in enumerate(["ERBB2","GRB7","E2F"]):
            x, y, w, h = 47+144*j, 138-i*109, 116, 90
            lo,hi,ticks = ranges[i][j] if j < 2 else (-.32,.32,[-.2,0,.2])
            fy = scale(lo,hi,y,h)
            g.axes((x,y,w,h),ticks,fy)
            if j == 0:
                g.label(6,y+h/2,co,"paneltitle,rotate=90")
                g.label(18,y+h/2,["VST units",r"log\(_2\) intensity"][i],"rotate=90")
            if j == 2:
                g.line(x,fy(0),x+w,fy(0),"slate,dashed,line width=.55bp")
            g.line(x+w/2,y,x+w/2,y+h,"slate,densely dotted,line width=.8bp")
            for k,level in enumerate(LEVELS):
                row = means.loc[(co,key,level)]
                assert lo < row.lower <= row["mean"] <= row.upper < hi
                mid = x+(k+.5)*w/4
                color = "blue" if level <= 0 else "rust"
                g.add(f"% {co} {key} {level:+}: mean {row['mean']:.6f}, 95% CI [{row.lower:.6f}, {row.upper:.6f}]")
                g.line(mid,fy(row.lower),mid,fy(row.upper),color+",line width=1.2bp")
                for limit in [row.lower,row.upper]:
                    g.line(mid-3.1,fy(limit),mid+3.1,fy(limit),color+",line width=.95bp")
                g.add(rf"\fill[{color}] ({mid:.3f},{fy(row['mean']):.3f}) circle[radius=2.2bp];")
                g.label(mid,y-8,CALLS[k])
    g.label(248,5,r"\textit{ERBB2} copy-number call")
    return g.tex()


def penalty(data):
    cv = data("cox_cv").sort_values("lambda")
    selected = data("survival_summary").set_index("rule")["lambda"]
    lam, one = selected["lambda.min"], selected["lambda.1se"]
    g = Drawing(165)
    ranges = [(.00011,.06,10,36,[10,15,20,25,30,35],[.0002,.001,.005,.02]),
              (.0103,.054,12,12.75,[12,12.2,12.4,12.6],[.012,.02,.03,.05])]
    for i,(l,r,lo,hi,ticks,xticks) in enumerate(ranges):
        x,y,w,h = 36+228*i,33,188,109
        vals = cv if i == 0 else cv[cv["lambda"] >= lam/2.2]
        fx = scale(math.log(l),math.log(r),x,w)
        fy = scale(lo,hi,y,h)
        g.label(x,156, [r"A\quad Full penalty range",r"B\quad Near the minimum"][i],
                "paneltitle,anchor=west")
        g.axes((x,y,w,h),ticks,fy)
        if i == 0:
            g.label(5,y+h/2,"CV deviance","rotate=90")
        for value in xticks:
            g.label(fx(math.log(value)), y-9,str(value),"minor")
        g.label(x+w/2,8,r"Penalty \(\lambda\) (log scale)")
        def points(n):
            return [f"({fx(math.log(k)):.3f},{fy(m+n*s):.3f})"
                    for k,m,s in zip(vals["lambda"],vals.cv_deviance,vals.se)]
        assert (vals.cv_deviance-vals.se).min() > lo and (vals.cv_deviance+vals.se).max() < hi
        g.add(r"\fill[band] " + " -- ".join(points(1)+points(-1)[::-1]) + " -- cycle;")
        g.add(r"\draw[blue,line width=1.35bp] " + " -- ".join(points(0)) + ";")
        if i:
            for loc in points(0):
                g.add(r"\fill[blue] "+loc+r" circle[radius=1.6bp];")
        for val, style in [(lam,"rust"),(one,"ink,dashed")]:
            at = fx(math.log(val))
            g.line(at,y,at,y+h,style+",line width=1.05bp")
    return g.tex()


def selection(data):
    flow = data("cohort_flow").set_index(["cohort","step"]).n
    def n(co, name):
        return int(flow.loc[(co.lower(),name)])

    vials, failed, extra, matched = (n("tcga", item) for item in
        ["vials checked for integer counts","fractional or otherwise invalid vials",
         "additional passing vials excluded","portal primary sample IDs with a STAR vial"])
    assert vials - failed - extra == matched == n("tcga","analysis patients")
    g = Drawing(197)
    for i,co in enumerate(COHORTS):
        mid = 112 + i*237
        patients = n(co,"clinical patients")
        eligible = n(co,"matched primary tumours")
        used = n(co,"analysis patients")
        col = ["blue","pine"][i]
        g.label(mid,188,co,"paneltitle,text="+col)
        for y, line in ((171,f"{patients:,} patients with clinical records"),
                        (119,f"{eligible:,} matched primary tumours"),
                        (17,f"{used:,} patients in the analysis")):
            g.add(rf"\fill[{col}!9] ({mid-101},{y-10}) rectangle ++(202,20);")
            g.label(mid,y,line,"paneltitle,text="+col)
        g.line(mid,161,mid,130,"slate,-{Stealth[length=3.5bp]}")
        # Leave a clear gap for the exclusion labels between nodes.
        offset = 27 if i == 0 else 14
        g.line(mid,109,mid,68+offset,"slate")
        g.line(mid,68-offset,mid,28,"slate,-{Stealth[length=3.5bp]}")
        g.label(mid,146,rf"{patients-eligible:,} without all required records","minor,fill=white,inner sep=2bp")
        if not i:
            notes = [f"{eligible-matched} without a STAR match",f"{vials:,} vials from {matched:,} samples",
                     f"{failed} failed count checks",f"{extra} extra passing vials removed"]
        else:
            assert used == eligible
            notes = ["One eligible sample per patient", "No further exclusions"]
        for k, label in enumerate(notes):
            g.label(mid,68+13*((len(notes)-1)/2-k),label,"minor,fill=white,inner sep=3bp")
    g.line(230,12,230,193)
    return g.tex()


def distributions(data):
    import numpy as np
    dat = data("validation_values")
    check = data("cna_level_medians").set_index(["cohort","cna"])
    g = Drawing(211)
    for i,co in enumerate(COHORTS):
        x,y,w,h = 36+228*i,44,188,142
        lo,hi,ticks = [(8.5,20.8,[10,12,14,16,18,20]),(6,15.2,[6,8,10,12,14])][i]
        fy = scale(lo,hi,y,h)
        g.axes((x,y,w,h),ticks,fy)
        g.label(x+w/2,201,co,"paneltitle")
        unit = ["VST",r"log\(_2\) intensity"][i]
        g.label(x-28,y+h/2,r"\textit{ERBB2} expression ("+unit+")","rotate=90")
        for j,call in enumerate(LEVELS):
            group = dat[(dat.cohort==co) & (dat.cna==call)].ERBB2.dropna().to_numpy()
            assert lo < group.min() and group.max() < hi
            a,m,b = np.quantile(group,[.25,.5,.75])
            assert np.isclose(check.loc[(co,call),"ERBB2"],m)
            inside = (group >= a-1.5*(b-a)) & (group <= b+1.5*(b-a))
            left,right = group[inside].min(),group[inside].max()
            mid = x+(j+.5)*w/4
            g.line(mid,fy(left),mid,fy(right),"frame")
            for z in [left,right]:
                g.line(mid-6,fy(z),mid+6,fy(z),"frame")
            g.add(rf"\draw[frame,fill={COLORS[j]}!82] ({mid-12},{fy(a):.3f}) rectangle ({mid+12},{fy(b):.3f});")
            g.line(mid-12,fy(m),mid+12,fy(m),"ink,line width=1.3bp")
            for z in group[~inside]:
                g.add(rf"\fill[slate,opacity=.55] ({mid},{fy(z):.3f}) circle[radius=.97bp];")
            g.label(mid,y-8,CALLS[j])
            g.label(mid,y-20,f"n = {len(group):,}","minor")
        g.label(x+w/2,8,r"\textit{ERBB2} copy-number call")
    return g.tex()


def exhibits(folder):
    import pandas as pd

    def data(name):
        return pd.read_csv(folder / (name+".tsv"), sep="\t")
    for name, source in tables(data):
        yield Path("tables") / (name+".tex"), source
    for func in (pca,heatmap,dose,penalty,selection,distributions):
        yield Path("figures") / (func.__name__+".tex"), func(data)


def regenerate(folder, check):
    if not folder.is_dir():
        raise SystemExit(f"Pass --tables with the path to the repository's results/tables directory: {folder}")
    generated = dict(exhibits(folder))
    for relative, source in generated.items():
        dest = HERE / relative
        if check:
            if source != dest.read_text(encoding="utf-8"):
                raise SystemExit(f"Different content in {relative}. Review the data and run --refresh if appropriate.")
        else:
            dest.parent.mkdir(exist_ok=True)
            dest.write_text(source, encoding="utf-8", newline="\n")
    print("Verified" if check else "Rebuilt",len(generated),"LaTeX exhibits.")


def latex(source, outdir, passes=1):
    for _ in range(passes):
        run = subprocess.run(["pdflatex","-halt-on-error","-interaction=nonstopmode","-file-line-error",
                              "-no-shell-escape",f"-output-directory={outdir}",str(source)],
                             cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        output = run.stdout.decode("utf-8", errors="replace")
        if run.returncode:
            raise SystemExit(output[-3000:])
    if "Overfull" in output:
        print("Review line or page overflows in",outdir / (source.stem+".log"))
    return outdir / (source.stem+".pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--refresh", action="store_true", help="Regenerate all six figures and six tables from TSVs")
    group.add_argument("--check", action="store_true", help="Check all saved exhibits against the TSVs without writing")
    parser.add_argument("--tables", type=Path, default=HERE.parent/"results"/"tables", help="Path to derived TSV files")
    parser.add_argument("--no-pdf", action="store_true", help="Skip compilation of the paper")
    parser.add_argument("--word", action="store_true", help="Also export editable text and native tables to Word")
    parser.add_argument("--output", type=Path, default=HERE/"build", help="Destination for local output files")
    args = parser.parse_args()
    if args.refresh or args.check:
        regenerate(args.tables, args.check)
    if args.check:
        return
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    if not args.no_pdf:
        print(latex(HERE / "main.tex", out, passes=2))
    if args.word:
        export_word(out / "main.docx")


# Word is an optional presentation of the same hand-edited source. This parser
# recognises the report's small set of commands. It isn't a general TeX reader.
def blocks():
    document = (HERE / "main.tex").read_text(encoding="utf-8")
    body = document.split(r"\begin{document}", 1)[1].split(r"\end{document}", 1)[0]
    for line in map(str.strip, body.splitlines()):
        if not line or line.startswith("%"):
            continue
        if line == r"\newpage":
            yield "newpage", []
        elif line.startswith((r"\chart{", r"\tableblock{")):
            key, rest = line[1:-1].split("{", 1)
            yield key, rest.split("}{", 3 if key == "tableblock" else 2)
        elif match := re.fullmatch(r"\\(major|minor|layout|reporttitle|subtitle|byline|refentry|smallpar|filepair)\{(.*)\}", line):
            yield match[1], [match[2]]
        else:
            yield "body", [line]


def render_charts(names, folder):
    """Typeset each illustration on a page of its natural size, then render for Word."""
    src = r"""\documentclass[11pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathptmx}
\usepackage[scaled=.92]{helvet}
\input{plotstyle}
\usepackage[paperwidth=466bp,paperheight=340bp,margin=1bp]{geometry}
\pagestyle{empty}
\setlength{\topskip}{0pt}
\newcommand{\singlechart}[1]{%
\setbox0=\hbox{\input{figures/#1}\unskip}%
\pdfpagewidth=\dimexpr\wd0+2bp\relax
\pdfpageheight=\dimexpr\ht0+\dp0+2bp\relax
\noindent\box0\par\clearpage}
\begin{document}
"""
    src += "\n".join(r"\singlechart{" + name + "}" for name in names) + "\n" + r"\end{document}"
    source = folder / "plates.tex"
    source.write_text(src, encoding="utf-8")
    pdf = latex(source, folder)
    subprocess.run(["pdftocairo","-png","-r","480",str(pdf),str(folder/"plate")], check=True)
    plates = sorted(folder.glob("plate-*.png"), key=lambda p: int(p.stem.split("-")[-1]))
    return dict(zip(names, plates, strict=True))


def plain(text):
    symbols = {r"\%":"%", r"\_":"_", r"\&":"&", r"\#":"#", "--":"–", "'":"’",
               chr(96):"‘", r"\leq ":"≤", r"\leq":"≤", r"\geq":"≥", r"\lambda":"λ",
               r"\alpha":"α", r"\beta":"β", r"\kappa":"κ", r"\Delta":"Δ", r"\pm":"±",
               r"\times":"×", r"\rho":"ρ", r"\(_2\)":"₂"}
    for key, value in symbols.items():
        text = text.replace(key, value)
    text = re.sub(r"\\\((.*?)\\\)", lambda m: m[1].replace("-", "−"), text)
    if "\\" in text:
        raise ValueError(f"Unknown inline LaTeX in Word export: {text}")
    return text


def add_text(par, source):
    from docx.opc.constants import RELATIONSHIP_TYPE as RT
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import RGBColor

    def runs(s, italic=False, bold=False):
        for i, t in enumerate(re.split(r"\^\{([^{}]+)\}", plain(s))):
            if t:
                run = par.add_run(t)
                if italic:
                    run.italic = True
                if bold:
                    run.bold = True
                if i % 2:
                    run.font.superscript = True

    pattern = r"\\(textit|textbf|href)\{([^{}]*)\}(?:\{([^{}]*)\})?"
    end = 0
    for m in re.finditer(pattern, source):
        runs(source[end:m.start()])
        if m[1] == "href":
            link = OxmlElement("w:hyperlink")
            link.set(qn("r:id"),par.part.relate_to(m[2], RT.HYPERLINK, is_external=True))
            r = par.add_run(plain(m[3]))
            r.font.color.rgb = RGBColor.from_string("236682")
            r.underline = True
            link.append(r._r)
            par._p.append(link)
        else:
            runs(m[2],italic=m[1]=="textit",bold=m[1]=="textbf")
        end = m.end()
    runs(source[end:])


def word_table(doc, name, width):
    from docx.enum.text import WD_ALIGN_PARAGRAPH as Align
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Inches

    widths = {"cohorts": [.388,.298,.314], "expression": [.08,.146,.08,.17,.13,.11,.284],
              "hallmarks": [.295,.15,.172,.158,.225], "validation": [.15,.28,.31,.26],
              "adjustment": [.185,.153,.127,.148,.387], "coefficients": [.20,.142,.158]*2}
    source = (HERE/"tables"/(name+".tex")).read_text(encoding="utf-8")
    rows = [s[:-2].strip().split(" & ") for s in source.splitlines() if s.endswith(r"\\")]
    alignment = re.search(r"([lr]+)@\{\}\}",source)[1]
    tab = doc.add_table(rows=0, cols=len(alignment))
    tab.autofit = False
    for col, fraction in zip(tab.columns,widths[name],strict=True):
        col.width = Inches(width*fraction)
    prop = tab._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge in ("top","bottom","insideH"):
        border = OxmlElement("w:"+edge)
        for k,v in [("val","single"), ("sz","4"), ("color","CAD7DB" if edge=="insideH" else "8399A2")]:
            border.set(qn("w:"+k),v)
        borders.append(border)
    prop.append(borders)
    pad = OxmlElement("w:tblCellMar")
    for side in ("left","right","top","bottom"):
        tag = OxmlElement("w:"+side)
        tag.set(qn("w:type"),"dxa")
        tag.set(qn("w:w"),"58" if side in ("left","right") else "25")
        pad.append(tag)
    prop.append(pad)
    for i,values in enumerate(rows):
        row = tab.add_row()
        tr = row._tr.get_or_add_trPr()
        tr.append(OxmlElement("w:cantSplit"))
        if i == 0:
            tr.append(OxmlElement("w:tblHeader"))
        for j, (cell, val, side) in enumerate(zip(row.cells, values, alignment, strict=True)):
            p = cell.paragraphs[0]
            p.style = "Column header" if i == 0 else "Data cell"
            p.alignment = Align.RIGHT if side == "r" else Align.LEFT
            if name == "coefficients" and j == 3:
                p.paragraph_format.left_indent = Inches(.18)
            if i == 0:
                fill = OxmlElement("w:shd")
                fill.set(qn("w:fill"),"EAF0F3")
                cell._tc.get_or_add_tcPr().append(fill)
            add_text(p, val)


def export_word(destination):
    from docx import Document
    from docx.enum.style import WD_STYLE_TYPE
    from docx.enum.text import WD_TAB_ALIGNMENT, WD_ALIGN_PARAGRAPH as Align
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Cm, Inches, Pt, RGBColor

    doc = Document()
    section = doc.sections[0]
    section.page_width,section.page_height = Cm(21),Cm(29.7)
    section.left_margin = section.right_margin = Cm(2.2)
    section.top_margin,section.bottom_margin = Cm(1.82),Cm(1.85)
    section.header_distance = section.footer_distance = Cm(.82)
    width = (section.page_width-section.left_margin-section.right_margin)/914400
    styles = doc.styles
    ink,slate,blue = "1C313C","405A66","246782"

    def style(name,size,after,before=0,weight=False,color=ink,leading=1.02):
        st = styles[name] if name in styles else styles.add_style(name,WD_STYLE_TYPE.PARAGRAPH)
        if name != "Normal":
            st.base_style = styles["Normal"]
        font = st.font
        font.name, font.size, font.bold, font.italic = "Times New Roman",Pt(size),weight,False
        font.color.rgb = RGBColor.from_string(color)
        fonts = st.element.get_or_add_rPr().rFonts
        for key in list(fonts.attrib):
            if "theme" in key.lower():
                del fonts.attrib[key]
        for prop in st.element.xpath("./w:pPr/w:pBdr|./w:rPr/w:spacing|./w:rPr/w:kern"):
            prop.getparent().remove(prop)
        pf = st.paragraph_format
        pf.line_spacing, pf.space_after, pf.space_before = leading,Pt(after),Pt(before)
        pf.widow_control = True
        if name in ("Title","Heading 1","Heading 2","Table label"):
            pf.keep_with_next = True

    style("Normal",12,5.5,leading=1.055)
    style("Opening",12,4,leading=1.01)
    style("Title",19.5,4,weight=True)
    style("Subtitle line",13.5,4,color=blue)
    style("Author",11,7,color=slate)
    style("Heading 1",15.5,4,6,True)
    style("Heading 2",13,4,6,True)
    style("Reference",10.5,4,leading=1.025)
    style("Source",10.5,4)
    style("Table label",11,3,4,True)
    style("Data cell",10.5,0,leading=1)
    style("Column header",10,0,weight=True,leading=1)
    style("Figure note",10,6,2,color=slate)
    style("Running",9,0,color=slate)
    styles["Reference"].paragraph_format.left_indent = Inches(.18)
    styles["Reference"].paragraph_format.first_line_indent = Inches(-.18)
    for n in ("Reference","Figure note"):
        styles[n].paragraph_format.keep_together = True
    for is_header,p in [(True,section.header.paragraphs[0]),(False,section.footer.paragraphs[0])]:
        p.style = "Running"
        p.paragraph_format.tab_stops.add_tab_stop(Inches(width-.02),WD_TAB_ALIGNMENT.RIGHT)
        if is_header:
            p.add_run("University College Dublin     ANAT40040\tAssignment 2     Gene expression analysis and interpretation")
        else:
            p.add_run("Sanidhya Singh\t")
            fld = OxmlElement("w:fldSimple")
            fld.set(qn("w:instr"),"PAGE")
            p._p.append(fld)
    doc.core_properties.author = "Sanidhya Singh"
    doc.core_properties.subject = "ANAT40040 Assignment 2, University College Dublin"
    doc.core_properties.comments = ""
    doc.core_properties.created = doc.core_properties.modified = datetime.now(timezone.utc)
    document = list(blocks())
    doc.core_properties.title = next(args[0] for key,args in document if key=="reporttitle")
    names = [a[1] for key,a in document if key=="chart"]
    style_map = {"reporttitle":"Title", "subtitle":"Subtitle line", "byline":"Author", "major":"Heading 1",
                 "minor":"Heading 2", "refentry":"Reference","smallpar":"Source","filepair":"Source"}
    new_page = False
    with tempfile.TemporaryDirectory() as work:
        figures = render_charts(names,Path(work))
        for key,args in document:
            if key == "layout":
                style_map["body"] = "Opening" if args[0] == "opening" else "Normal"
                continue
            if key == "newpage":
                new_page = True
                continue
            if key == "chart":
                no, name, note = args
                p = doc.add_paragraph()
                p.alignment = Align.CENTER
                p.paragraph_format.keep_with_next = True
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing = 1
                pic = p.add_run().add_picture(str(figures[name]),width=Inches(width-.12))
                cap = doc.add_paragraph(style="Figure note")
                label = cap.add_run(f"Figure {no}. ")
                label.bold = True
                label.font.color.rgb = RGBColor.from_string(blue)
                add_text(cap,note)
                pic._inline.docPr.set("descr",cap.text)
            elif key == "tableblock":
                no,name,title,note = args
                p = doc.add_paragraph(style="Table label")
                p.add_run(f"Table {no}. ").font.color.rgb = RGBColor.from_string(blue)
                add_text(p,title)
                word_table(doc,name,width)
                add_text(doc.add_paragraph(style="Figure note"),note)
            else:
                p = doc.add_paragraph(style=style_map[key])
                add_text(p,args[0])
            if new_page:
                p.paragraph_format.page_break_before = True
                new_page = False
    doc.save(destination)
    print(destination)


if __name__ == "__main__":
    main()
