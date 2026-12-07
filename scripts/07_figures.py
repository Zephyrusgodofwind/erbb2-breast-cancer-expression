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
    data = table("pca_scores")
    variance = table("pca_summary").set_index("PC").percent
    fig, ax = plt.subplots(figsize=(7.1, 3.75), layout="constrained")
    rng = np.random.default_rng(2026)
    d = data.iloc[rng.permutation(len(data))]
    cols = d.group.map({"positive": positive, "nonpositive": nonpositive})
    ax.scatter(d.PC1, d.PC2, s=12, c=cols, alpha=.62, linewidths=0)
    ax.set_xlabel(f"PC1 ({variance['PC1']:.1f}% of variance)")
    ax.set_ylabel(f"PC2 ({variance['PC2']:.1f}% of variance)")
    for direction in ("x", "y"):
        ax.grid(axis=direction, color="#e8ecec", linewidth=.5)
    ax.set_axisbelow(True)
    labels = [(nonpositive,"CNA ≤ 0","nonpositive"),(positive,"CNA > 0","positive")]
    handles = [Line2D([],[],marker="o",mec="none",mfc=c,ls="none",ms=6,
                      label=f"{s} (n = {(data.group==g).sum():,})") for c,s,g in labels]
    ax.legend(handles=handles, loc="upper right", frameon=True, facecolor="white", edgecolor="none")
    save(fig,"01_pca")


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


def cox_curve():
    d=table("cox_cv").sort_values("lambda")
    summary=table("survival_summary").set_index("rule")
    f,ax=plt.subplots(figsize=(6.75,2.45),layout="constrained")
    x=np.log(d["lambda"].to_numpy()); y=d.cv_deviance.to_numpy(); se=d.se.to_numpy()
    ax.fill_between(x,y-se,y+se,color="#d8e6e9",alpha=.85,label="±1 standard error")
    ax.plot(x,y,color=nonpositive,lw=1.6)
    for rule,col,style,lab in [("lambda.min",positive,"-","Minimum"),("lambda.1se","#5a6472","--","One-SE")]:
        ax.axvline(np.log(summary.loc[rule,"lambda"]),color=col,ls=style,lw=1.3,label=lab)
    ax.set(xlabel="log(λ), increasing penalty →",ylabel="CV partial-likelihood deviance")
    ax.legend(loc="best",fontsize=8.3,frameon=False,ncol=1)
    save(f,"04_cox_tuning")


if __name__=="__main__":
    pca_plot()
    heatmap()
    validation()
    cox_curve()
