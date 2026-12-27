"""Generate the report figures from the numerical outputs, using the full sample sets."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.stats import zscore

tables = Path("results/tables")
figures = Path("results/figures")
figures.mkdir(exist_ok=True, parents=True)
positive = "#b74b33"
nonpositive = "#33718c"
dark = "#222c34"
pale = "#d6dee1"
levels = [-1, 0, 1, 2]
level_colours = ["#425e86", "#c5d5da", "#e7a25b", "#9d3e2e"]
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10.2,
                     "axes.labelcolor":dark, "text.color":dark,
                     "axes.titleweight":"bold", "axes.labelsize":10.5,
                     "axes.edgecolor":"#9faab0", "xtick.color":dark, "ytick.color":dark,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "axes.linewidth":0.65, "xtick.major.width":0.6, "ytick.major.width":0.6,
                     "figure.facecolor":"white", "savefig.facecolor":"white", "pdf.fonttype":42})


def table(name):
    return pd.read_csv(tables / f"{name}.tsv", sep="\t")


def save(fig, name):
    fig.savefig(figures / f"{name}.png", dpi=270, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)


def pca_plot():
    """Recolour exactly the same coordinates to examine subtype composition."""
    data = table("pca_scores")
    variance = table("pca_summary").set_index("PC").percent
    annotated = data.dropna(subset=["subtype"])
    rows = []
    for pc in ("PC1", "PC2"):
        total = ((annotated[pc] - annotated[pc].mean()) ** 2).sum()
        for variable in ("group", "subtype"):
            fitted = annotated.groupby(variable)[pc].transform("mean")
            residual = ((annotated[pc] - fitted) ** 2).sum()
            rows.append(dict(PC=pc, variable=variable, n=len(annotated), r2=1-residual/total))
    pd.DataFrame(rows).to_csv(tables / "pca_case_mix.tsv", sep="\t", index=False)

    colours = {"BRCA_LumA": "#267a65", "BRCA_LumB": "#9562a5",
               "BRCA_Basal": "#bd482d", "BRCA_Her2": "#21659a",
               "BRCA_Normal": "#b18a16", "Missing": "#a8acb0"}
    names = ["Luminal A", "Luminal B", "Basal-like", "HER2-enriched", "Normal-like", "Missing"]
    palettes = [{"nonpositive": nonpositive, "positive": positive}, colours]
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.64), sharex=True, sharey=True)
    fig.subplots_adjust(left=.085, bottom=.32, top=.89, right=.985, wspace=.10)
    data = data.sample(frac=1, random_state=41040)
    for i, (ax, key, title) in enumerate(zip(axes, ["group", "subtype"],
                                             ["A   ERBB2 copy number", "B   Intrinsic subtype"])):
        labels = data[key].fillna("Missing")
        ax.scatter(data.PC1, data.PC2, s=8, c=labels.map(palettes[i]), alpha=.67, linewidths=0)
        ax.set_title(title, fontsize=11, loc="left")
        ax.set_xlabel(f"PC1 ({variance['PC1']:.1f}%)", fontsize=10)
        ax.tick_params(labelsize=9)
        ax.grid(color="#e6ebed", linewidth=.5)
        ax.set_axisbelow(True)
        keys = list(palettes[i])
        entries = names if i else [f"CNA ≤ 0 (n = {labels.eq(keys[0]).sum()})",
                                    f"CNA > 0 (n = {labels.eq(keys[1]).sum()})"]
        handles = [Line2D([], [], marker="o", mec="none", mfc=col, ls="none",
                          ms=5.8, label=lab) for col, lab in zip(palettes[i].values(), entries)]
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(.50, -.22),
                  frameon=False, ncol=3 if i else 1, fontsize=8.9, handlelength=.65,
                  columnspacing=.9, handletextpad=.36, borderaxespad=0, labelspacing=.45)
    axes[0].set_ylabel(f"PC2 ({variance['PC2']:.1f}%)", fontsize=10)
    save(fig, "01_pca")


def dose_profile():
    """Show the four CNA categories, including the loss group within the comparator."""
    data = table("copy_number_means")
    fig, axes = plt.subplots(2, 3, figsize=(7.55, 4.65))
    fig.subplots_adjust(left=.12, right=.99, top=.91, bottom=.145, hspace=.34, wspace=.42)
    for i, cohort in enumerate(["TCGA", "METABRIC"]):
        for j, feature in enumerate(["ERBB2", "GRB7", "E2F"]):
            ax = axes[i, j]
            part = data[(data.cohort == cohort) & (data.feature == feature)].set_index("cna").loc[levels]
            values = part["mean"].to_numpy()
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#e1e6e8", lw=.65)
            if j == 2:
                ax.set_ylim(-.32, .34)
                ax.set_yticks([-.2, 0, .2])
                ax.axhline(0, color="#8998a1", lw=.8, ls="--")
            else:
                ax.set_ylim(np.floor(part.lower.min())-.15, np.ceil(part.upper.max())+.15)
            ax.axvline(.5, color="#909da5", lw=.9, ls=":")
            for k, colour in enumerate([nonpositive, nonpositive, positive, positive]):
                ax.errorbar(levels[k], values[k], yerr=[[values[k]-part.lower.iloc[k]],
                             [part.upper.iloc[k]-values[k]]], fmt="o", color=colour,
                             ecolor=colour, ms=5.7, lw=1.6, capsize=3.1, capthick=1.3)
            if i == 0:
                ax.set_title(["ERBB2", "GRB7", "E2F score"][j], fontsize=11.4,
                             fontstyle="italic" if j < 2 else "normal")
            if j == 0:
                ax.set_ylabel(cohort + "\n" + ("VST" if i == 0 else "log₂ intensity"),
                              fontsize=10.4, fontweight="bold")
            if j == 2:
                ax.set_ylabel("Mean z-score", fontsize=9.6)
            ax.set_xlim(-1.5, 2.5)
            ax.set_xticks(levels, ["−1", "0", "+1", "+2"])
            ax.tick_params(axis="both", labelsize=9.6)
    fig.supxlabel("ERBB2 copy-number call", y=.015, fontsize=10.6)
    save(fig, "05_copy_number_means")


def cox_curve():
    d = table("cox_cv").sort_values("lambda")
    summary = table("survival_summary").set_index("rule")
    f, axes = plt.subplots(1, 2, figsize=(7.6, 2.75))
    f.subplots_adjust(left=.088, right=.98, bottom=.24, top=.86, wspace=.28)
    for idx, ax in enumerate(axes):
        v = d if idx == 0 else d[d["lambda"] >= summary.loc["lambda.min", "lambda"] / 2.2]
        x = v["lambda"].to_numpy()
        y, se = v.cv_deviance.to_numpy(), v.se.to_numpy()
        ax.set_xscale("log")
        ax.fill_between(x, y-se, y+se, color="#dce8ed", alpha=.92)
        ax.plot(x, y, color=nonpositive, lw=1.65, marker="o" if idx else None, ms=3)
        for rule, col, style in [("lambda.min", positive, "-"), ("lambda.1se", "#414854", "--")]:
            ax.axvline(summary.loc[rule, "lambda"], color=col, ls=style, lw=1.35)
        ax.set_xlabel("Penalty λ (log scale)", fontsize=10)
        ax.set_title(["A   Full penalty range", "B   Near the minimum"][idx], fontsize=11, loc="left")
        ax.grid(axis="y", color="#e5e9ec", lw=.5)
        ax.tick_params(labelsize=9.5)
        ax.minorticks_off()
    axes[0].set_ylabel("CV deviance", fontsize=10)
    axes[0].set_xticks([.0002, .001, .005, .02], ["0.0002", "0.001", "0.005", "0.02"])
    axes[1].set_xticks([.012, .02, .03, .05], ["0.012", "0.02", "0.03", "0.05"])
    save(f, "04_cox_tuning")



def heatmap():
    heat = table("heatmap_vst").set_index("gene")
    scores = table("pca_scores").set_index("SAMPLE_ID").loc[heat.columns]
    standardized = zscore(heat.to_numpy(), axis=1, ddof=1)
    rows = leaves_list(linkage(standardized, method="average", metric="euclidean"))
    cols = leaves_list(linkage(standardized.T, method="average", metric="euclidean"))
    matrix = standardized[rows][:,cols]
    ordering = pd.DataFrame({"SAMPLE_ID":heat.columns[cols], "position":np.arange(1,len(cols)+1)})
    ordering.to_csv(tables / "heatmap_sample_order.tsv", index=False, sep="\t")
    fig = plt.figure(figsize=(7.4,5.25), layout="constrained")
    gs = fig.add_gridspec(4,1,height_ratios=[.29,.15,4.0,.36])
    ax_key = fig.add_subplot(gs[0]); ax_key.axis("off")
    ax_key.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(level_colours,
                       ["−1 loss","0 neutral","+1 gain","+2 high amplification"])],
                  loc="center",ncol=4,frameon=False,fontsize=9.4,columnspacing=1.6)
    ax_ann = fig.add_subplot(gs[1]); ax = fig.add_subplot(gs[2]); cax = fig.add_subplot(gs[3])
    ax_ann.imshow(scores.cna.iloc[cols].map(dict(zip(levels,range(4)))).to_numpy()[None,:],
                  aspect="auto",cmap=ListedColormap(level_colours),vmin=-.5,vmax=3.5,interpolation="nearest")
    ax_ann.set_yticks([0],labels=["CNA"],fontsize=8); ax_ann.tick_params(length=0); ax_ann.set_xticks([])
    for s in ax_ann.spines.values():s.set_visible(False)
    cmap=LinearSegmentedColormap.from_list("expression",["#255781","#8ebed0","#f8f6f0","#e5a377","#a63f34"])
    im=ax.imshow(matrix,cmap=cmap,vmin=-2.5,vmax=2.5,aspect="auto",interpolation="nearest")
    ax.set_yticks(range(len(rows)),labels=heat.index[rows],fontsize=8.5,fontstyle="italic")
    ax.tick_params(length=0,pad=3); ax.set_xticks([])
    for s in ax.spines.values():s.set_visible(False)
    cax.axis("off")
    bar_ax=cax.inset_axes([.22,.55,.55,.32])
    cb=fig.colorbar(im,cax=bar_ax,orientation="horizontal",ticks=[-2.5,0,2.5])
    cb.outline.set_visible(False); cb.ax.tick_params(labelsize=8, length=2)
    cb.set_label("Gene expression (row z-score)",fontsize=9,labelpad=1.5)
    save(fig,"02_heatmap")


def validation():
    dat = table("validation_values")
    fig, axes=plt.subplots(1,2,figsize=(7.4,3.0),layout="constrained")
    for ax,cohort,yname in zip(axes,["TCGA","METABRIC"],["ERBB2 expression (VST)","ERBB2 expression (log₂ intensity)"]):
        d=dat[dat.cohort==cohort]
        groups=[d.loc[d.cna.eq(level),"ERBB2"].dropna().to_numpy() for level in levels]
        b=ax.boxplot(groups, widths=.58, patch_artist=True, showfliers=True,
                     medianprops={"color":"#172b39","linewidth":1.15},
                     whiskerprops={"color":"#65737c","linewidth":.8}, capprops={"color":"#65737c","linewidth":.8},
                     flierprops={"marker":".","markersize":2.4,"markerfacecolor":"#71848a",
                                 "markeredgewidth":0,"alpha":.6})
        for patch,col in zip(b["boxes"],level_colours):
            patch.set(facecolor=col,edgecolor="#546975",linewidth=.7,alpha=.84)
        ax.set_xticks(range(1,5),[f"{i:+d}" if i else "0" for i in levels])
        ax.set(xlabel="ERBB2 copy-number call",ylabel=yname)
        ax.set_title(cohort,fontsize=11.2); ax.grid(axis="y",color="#e7ebed",linewidth=.55);ax.set_axisbelow(True)
    save(fig,"03_validation_dose")


if __name__=="__main__":
    pca_plot()
    heatmap()
    validation()
    cox_curve()
    dose_profile()
