from pathlib import Path
import os
import json
import gzip
import shutil
import hashlib

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(os.environ.get("FIGURE1_PACKAGE_ROOT", Path(__file__).resolve().parents[3]))
DATA = Path(os.environ.get("FIGURE1_SOURCE_DATA_DIR", ROOT / "SourceData" / "MainFigures" / "Figure1"))
OUT = Path(os.environ.get("FIGURE1_OUTPUT_DIR", ROOT / "ReproducedFigure1"))
TEMP = Path(os.environ.get("FIGURE1_TEMP_DIR", OUT / "temp"))
OUT.mkdir(parents=True, exist_ok=True)
TEMP.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
FIG_W = 180 * MM
COLORS = {
    "Epithelial": "#0072B2",
    "T": "#D55E00",
    "Myeloid": "#009E73",
    "Other": "#D4D9DF",
}
SPECIES = {"Dog": "#4C566A", "Human": "#A44A3F"}
INK = "#20252B"
MID = "#667085"
LIGHT = "#D8DEE6"

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 7.0,
    "axes.titlesize": 8.0,
    "axes.labelsize": 7.0,
    "xtick.labelsize": 6.2,
    "ytick.labelsize": 6.2,
    "axes.linewidth": 0.55,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
})

dog = pd.read_csv(DATA / "Dog_UMAP_Source_Data.tsv.gz", sep="\t", compression="gzip")
human = pd.read_csv(DATA / "Human_UMAP_Source_Data.tsv.gz", sep="\t", compression="gzip")
human = human[human["analysis_inclusion"].eq("frozen_primary_contrast_eligible")].copy()

dog["species"] = "Dog"
dog["sample_id"] = dog["donor_id"]
dog["group"] = dog["condition"].replace({"CIE": "CIE"})
human["species"] = "Human"
human["sample_id"] = human["participant_id"]
human["group"] = human["disease_group"].replace({"Crohn": "Crohn"})

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

counts = pd.concat([
    dog.groupby(["species", "sample_id", "group", "display_level1"], observed=True).size().rename("cell_count").reset_index(),
    human.groupby(["species", "sample_id", "group", "display_level1"], observed=True).size().rename("cell_count").reset_index(),
], ignore_index=True)
counts.to_csv(OUT / "RECOVERED_CELL_COUNTS_BY_BIOLOGICAL_UNIT_RECOMPUTED.tsv", sep="\t", index=False)

source_manifest = pd.DataFrame([
    {"file": "Dog_UMAP_Source_Data.tsv.gz", "rows": len(dog), "sha256": sha(DATA / "Dog_UMAP_Source_Data.tsv.gz")},
    {"file": "Human_UMAP_Source_Data.tsv.gz", "rows": len(human), "sha256": sha(DATA / "Human_UMAP_Source_Data.tsv.gz")},
    {"file": "UMAP_METHODS.json", "rows": np.nan, "sha256": sha(DATA / "UMAP_METHODS.json")},
])
source_manifest.to_csv(OUT / "SOURCE_DATA_MANIFEST_RECOMPUTED.tsv", sep="\t", index=False)

def panel_label(ax, label, x=-0.08, y=1.05):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=9.2, fontweight="bold", va="bottom", ha="left", clip_on=False)

def clean_umap(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_aspect("equal", adjustable="datalim")

def plot_umap(ax, frame, title, species, label=None, subset=None, point_scale=1.0):
    f = frame if subset is None else frame[frame["group"].eq(subset)]
    order = ["Other", "Epithelial", "T", "Myeloid"]
    sizes = {"Other": 0.18*point_scale, "Epithelial": 0.20*point_scale, "T": 0.20*point_scale, "Myeloid": 0.23*point_scale}
    alphas = {"Other": 0.62, "Epithelial": 0.58, "T": 0.62, "Myeloid": 0.66}
    for lineage in order:
        q = f[f["display_level1"].eq(lineage)]
        ax.scatter(q["UMAP_1"], q["UMAP_2"], s=sizes[lineage], c=COLORS[lineage], alpha=alphas[lineage],
                   linewidths=0, rasterized=True, zorder=1 if lineage == "Other" else 2)
    clean_umap(ax)
    ax.set_title(title, loc="left", fontweight="bold", pad=4, color=SPECIES[species])
    if label: panel_label(ax, label)
    # compact coordinate cue, not a shared-space implication
    cue = "#6F7A8C"
    ax.annotate("", xy=(0.16, 0.065), xytext=(0.055, 0.065), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.60, color=cue, mutation_scale=7))
    ax.annotate("", xy=(0.055, 0.17), xytext=(0.055, 0.065), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.60, color=cue, mutation_scale=7))
    ax.text(0.175, 0.035, "UMAP1", transform=ax.transAxes, fontsize=5.4, color=cue, ha="left")
    ax.text(0.014, 0.185, "UMAP2", transform=ax.transAxes, fontsize=5.4, color=cue, rotation=90, va="bottom")

def cohort_header(ax, label="a"):
    ax.axis("off")
    panel_label(ax, label, x=-0.02, y=0.96)
    ax.text(0.00, 0.78, "Canine CIE discovery", color=SPECIES["Dog"], fontweight="bold", fontsize=8.2, transform=ax.transAxes)
    ax.plot([0.00, 0.47], [0.69, 0.69], color=SPECIES["Dog"], lw=1.0, transform=ax.transAxes, clip_on=False)
    ax.text(0.00, 0.50, "7 dogs", fontweight="bold", fontsize=9.5, transform=ax.transAxes)
    ax.text(0.12, 0.50, "3 healthy  +  4 CIE", fontsize=7.1, transform=ax.transAxes)
    ax.text(0.00, 0.29, "Duodenum  ·  38,186 cells  ·  donor-level inference", color=MID, fontsize=6.6, transform=ax.transAxes)

    ax.text(0.53, 0.78, "Human Crohn reference", color=SPECIES["Human"], fontweight="bold", fontsize=8.2, transform=ax.transAxes)
    ax.plot([0.53, 1.00], [0.69, 0.69], color=SPECIES["Human"], lw=1.0, transform=ax.transAxes, clip_on=False)
    ax.text(0.53, 0.50, "27 participants", fontweight="bold", fontsize=9.5, transform=ax.transAxes)
    ax.text(0.70, 0.50, "16 healthy  +  11 active Crohn", fontsize=7.1, transform=ax.transAxes)
    ax.text(0.53, 0.29, "Terminal ileum  ·  132,041 cells  ·  participant-level inference", color=MID, fontsize=6.6, transform=ax.transAxes)

def lineage_legend(fig, y):
    handles = [Line2D([0],[0], marker="o", lw=0, color=COLORS[k], markersize=4, label=k) for k in ["Epithelial","T","Myeloid","Other"]]
    fig.legend(handles=handles, ncol=4, frameon=False, loc="center", bbox_to_anchor=(0.5,y),
               handletextpad=0.35, columnspacing=1.15, fontsize=6.5)

def shared_legend_axis(ax):
    """One legend for panels b-d in a dedicated, data-free row."""
    ax.axis("off")
    handles = [Line2D([0], [0], marker="o", lw=0, color=COLORS[k], markersize=4.3, label=k)
               for k in ["Epithelial", "T", "Myeloid", "Other"]]
    ax.legend(handles=handles, ncol=4, frameon=False, loc="center",
              handletextpad=0.40, columnspacing=1.35, fontsize=6.6,
              borderaxespad=0.0)

def ordered_samples(frame, sample_col, group_col, group_order):
    meta = frame[[sample_col, group_col]].drop_duplicates()
    meta[group_col] = pd.Categorical(meta[group_col], categories=group_order, ordered=True)
    return meta.sort_values([group_col, sample_col])[sample_col].tolist()

def composition_axis(ax, frame, sample_col, group_col, group_order, species, title, show_y=True):
    samples = ordered_samples(frame, sample_col, group_col, group_order)
    tab = frame.groupby([sample_col, group_col, "display_level1"], observed=True).size().rename("n").reset_index()
    wide = tab.pivot_table(index=[sample_col, group_col], columns="display_level1", values="n", fill_value=0, observed=True)
    wide = wide.reindex(pd.MultiIndex.from_frame(frame[[sample_col, group_col]].drop_duplicates().set_index(sample_col).loc[samples].reset_index()))
    wide = wide.div(wide.sum(axis=1), axis=0)
    x = np.arange(len(wide))
    bottom = np.zeros(len(wide))
    for lin in ["Epithelial", "T", "Myeloid", "Other"]:
        val = wide[lin].to_numpy() if lin in wide else np.zeros(len(wide))
        ax.bar(x, val, bottom=bottom, width=0.68, color=COLORS[lin], linewidth=0)
        bottom += val
    ax.set_ylim(0, 1); ax.set_xlim(-0.7, len(wide)-0.3)
    ax.set_title(title, loc="left", fontsize=7.1, fontweight="bold", color=SPECIES[species], pad=3)
    ax.set_xticks([])
    if show_y:
        ax.set_yticks([0,0.5,1]); ax.set_yticklabels(["0","50","100"]); ax.set_ylabel("Recovered cells (%)", labelpad=2)
    else:
        ax.set_yticks([])
    ax.spines[["top","right"]].set_visible(False)
    ax.spines["left"].set_visible(show_y)
    # condition ribbons and group labels
    groups = [idx[1] for idx in wide.index]
    starts = []
    for g in group_order:
        inds = [i for i,z in enumerate(groups) if z == g]
        if inds:
            ax.plot([min(inds)-0.34,max(inds)+0.34], [-0.105,-0.105], color=SPECIES[species] if g not in ("Healthy",) else "#AAB2BC", lw=2.0, clip_on=False)
            ax.text((min(inds)+max(inds))/2, -0.225, f"{g} (n = {len(inds)})", ha="center", va="top", fontsize=6.2, color=MID, clip_on=False)
    return wide

def save_candidate(fig, stem, outdir=OUT, final_exports=False):
    outdir.mkdir(parents=True, exist_ok=True)
    if final_exports:
        fig.savefig(outdir / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
        fig.savefig(outdir / f"{stem}.svg", bbox_inches="tight", facecolor="white")
        fig.savefig(outdir / f"{stem}_Preview.png", dpi=300, bbox_inches="tight", facecolor="white")
        fig.savefig(TEMP / f"{stem}_600dpi.png", dpi=600, bbox_inches="tight", facecolor="white")
    else:
        for ext in ["png", "pdf", "svg"]:
            kwargs = {"dpi": 300} if ext == "png" else {}
            fig.savefig(outdir / f"{stem}.{ext}", bbox_inches="tight", facecolor="white", **kwargs)
    plt.close(fig)

def candidate_a(outdir=OUT, stem="Figure1_Final_V3", final_exports=False):
    fig = plt.figure(figsize=(FIG_W, 151*MM), facecolor="white")
    gs = fig.add_gridspec(4, 2, height_ratios=[0.68, 0.22, 3.03, 1.28], hspace=0.15, wspace=0.12,
                          left=0.07, right=0.985, top=0.97, bottom=0.115)
    axh = fig.add_subplot(gs[0,:]); cohort_header(axh)
    axleg = fig.add_subplot(gs[1,:]); shared_legend_axis(axleg)
    axd = fig.add_subplot(gs[2,0]); plot_umap(axd, dog, "Canine cell landscape", "Dog", "b", point_scale=1.15)
    axu = fig.add_subplot(gs[2,1]); plot_umap(axu, human, "Human cell landscape", "Human", "c", point_scale=0.96)
    sub = gs[3,:].subgridspec(1, 2, width_ratios=[0.33,0.67], wspace=0.12)
    ax1 = fig.add_subplot(sub[0,0]); composition_axis(ax1, dog, "donor_id", "group", ["Healthy","CIE"], "Dog", "Dog donors")
    panel_label(ax1, "d", x=-0.17, y=1.06)
    ax2 = fig.add_subplot(sub[0,1]); composition_axis(ax2, human, "participant_id", "group", ["Healthy","Crohn"], "Human", "Human participants", show_y=False)
    fig.text(0.50, 0.026, "Species-specific UMAP layouts; recovered-cell composition is descriptive and not an abundance test", ha="center", fontsize=5.8, color=MID)
    save_candidate(fig, stem, outdir=outdir, final_exports=final_exports)

def candidate_b():
    fig = plt.figure(figsize=(FIG_W, 151*MM), facecolor="white")
    gs = fig.add_gridspec(3, 4, height_ratios=[0.68, 2.48, 1.22], hspace=0.34, wspace=0.08,
                          left=0.065, right=0.985, top=0.97, bottom=0.105)
    axh = fig.add_subplot(gs[0,:]); cohort_header(axh)
    axes = [fig.add_subplot(gs[1,i]) for i in range(4)]
    plot_umap(axes[0], dog, "Healthy", "Dog", "b", subset="Healthy", point_scale=1.28)
    plot_umap(axes[1], dog, "CIE", "Dog", None, subset="CIE", point_scale=1.28)
    plot_umap(axes[2], human, "Healthy", "Human", "c", subset="Healthy", point_scale=1.02)
    plot_umap(axes[3], human, "Active Crohn", "Human", None, subset="Crohn", point_scale=1.02)
    axes[0].text(1.02, 1.12, "Canine", transform=axes[0].transAxes, ha="center", color=SPECIES["Dog"], fontsize=7.5, fontweight="bold")
    axes[2].text(1.02, 1.12, "Human", transform=axes[2].transAxes, ha="center", color=SPECIES["Human"], fontsize=7.5, fontweight="bold")
    lineage_legend(fig, 0.68)
    ax = fig.add_subplot(gs[2,:]); ax.axis("off"); panel_label(ax, "d", x=-0.025, y=0.98)
    # compact condition-by-lineage recovered-cell proportions
    x0 = [0.12, 0.32, 0.62, 0.82]
    groups = [(dog,"Healthy","Dog"),(dog,"CIE","Dog"),(human,"Healthy","Human"),(human,"Crohn","Human")]
    for xpos,(frame,g,sp) in zip(x0,groups):
        q = frame[frame["group"].eq(g)]["display_level1"].value_counts(normalize=True)
        y = 0.72
        ax.text(xpos, 0.93, g, ha="center", va="top", fontsize=6.6, fontweight="bold", color=SPECIES[sp], transform=ax.transAxes)
        for lin in ["Epithelial","T","Myeloid","Other"]:
            ax.scatter([xpos],[y],s=60+330*q.get(lin,0),color=COLORS[lin],alpha=0.85,edgecolor="white",linewidth=0.4,transform=ax.transAxes)
            ax.text(xpos, y-0.13, f"{100*q.get(lin,0):.0f}%", ha="center", va="top", fontsize=5.7, color=MID, transform=ax.transAxes)
            y -= 0.20
    for j,lin in enumerate(["Epithelial","T","Myeloid","Other"]):
        ax.text(0.01, 0.72-j*0.20, lin, ha="left", va="center", fontsize=6.3, color=COLORS[lin] if lin!="Other" else MID, transform=ax.transAxes)
    ax.plot([0.46,0.46],[0.08,0.93],color=LIGHT,lw=0.7,transform=ax.transAxes)
    ax.text(0.5, 0.02, "Bubble area represents the fraction of recovered cells within each condition; descriptive only", ha="center", fontsize=5.8, color=MID, transform=ax.transAxes)
    save_candidate(fig, "Candidate_B_Condition_Facets")

def candidate_c():
    fig = plt.figure(figsize=(FIG_W, 151*MM), facecolor="white")
    gs = fig.add_gridspec(3, 2, height_ratios=[0.68, 2.72, 1.68], hspace=0.31, wspace=0.12,
                          left=0.075, right=0.985, top=0.97, bottom=0.105)
    axh = fig.add_subplot(gs[0,:]); cohort_header(axh)
    axd = fig.add_subplot(gs[1,0]); plot_umap(axd, dog, "Canine cell landscape", "Dog", "b", point_scale=1.12)
    axu = fig.add_subplot(gs[1,1]); plot_umap(axu, human, "Human cell landscape", "Human", "c", point_scale=0.95)
    lineage_legend(fig, 0.70)
    ax = fig.add_subplot(gs[2,:]); panel_label(ax, "d", x=-0.045, y=1.02)
    ax.set_title("Recovered-cell coverage across biological units", loc="left", fontweight="bold", pad=5)
    dmeta = dog[["donor_id","group"]].drop_duplicates(); dmeta["species"]="Dog"; dmeta=dmeta.rename(columns={"donor_id":"sample_id"})
    hmeta = human[["participant_id","group"]].drop_duplicates(); hmeta["species"]="Human"; hmeta=hmeta.rename(columns={"participant_id":"sample_id"})
    meta = pd.concat([dmeta,hmeta],ignore_index=True)
    meta["group_rank"] = meta["group"].map({"Healthy":0,"CIE":1,"Crohn":1})
    meta["species_rank"] = meta["species"].map({"Dog":0,"Human":1})
    meta = meta.sort_values(["species_rank","group_rank","sample_id"]).reset_index(drop=True)
    pivot = counts.pivot_table(index=["species","sample_id","group"],columns="display_level1",values="cell_count",fill_value=0,observed=True)
    for ix,row in meta.iterrows():
        vals = pivot.loc[(row.species,row.sample_id,row.group)]
        for iy,lin in enumerate(["Epithelial","T","Myeloid","Other"]):
            n = float(vals.get(lin,0))
            size = 6 + 14*np.sqrt(n/100)
            ax.scatter(ix, 3-iy, s=size, color=COLORS[lin], alpha=0.82, edgecolor="white", linewidth=0.35)
    ax.set_yticks([3,2,1,0]); ax.set_yticklabels(["Epithelial","T","Myeloid","Other"])
    ax.set_xlim(-1, len(meta)); ax.set_ylim(-0.65,3.75); ax.set_xticks([])
    ax.spines[["top","right","bottom"]].set_visible(False); ax.spines["left"].set_color(LIGHT)
    ax.grid(axis="y", color="#EDF0F3", lw=0.55)
    # group spans
    for sp,groupsp in meta.groupby("species",sort=False):
        ids=groupsp.index.to_numpy(); ax.text(ids.mean(),-0.48,sp,ha="center",va="top",fontweight="bold",color=SPECIES[sp],fontsize=6.7)
    boundary = len(dmeta)-0.5
    ax.axvline(boundary,color="#AEB6C0",lw=0.75)
    for g, q in meta.groupby(["species","group"],sort=False):
        ids=q.index.to_numpy(); color="#AAB2BC" if g[1]=="Healthy" else SPECIES[g[0]]
        ax.plot([ids.min()-0.35,ids.max()+0.35],[3.58,3.58],color=color,lw=2.0,clip_on=False)
        ax.text(ids.mean(),3.70,g[1],ha="center",va="bottom",fontsize=5.8,color=MID)
    # size key
    for j,n in enumerate([100,1000,5000]):
        ax.scatter(len(meta)-8+j*3, -0.12, s=6+14*np.sqrt(n/100), facecolor="none", edgecolor=MID, lw=0.6)
        ax.text(len(meta)-8+j*3, -0.42, f"{n:,}",ha="center",va="top",fontsize=5.2,color=MID)
    ax.text(len(meta)-8,0.20,"cells",ha="center",fontsize=5.4,color=MID)
    fig.text(0.50, 0.028, "Circle area encodes recovered cells; sample-level coverage is descriptive and not an abundance test", ha="center", fontsize=5.8, color=MID)
    save_candidate(fig, "Candidate_C_Donor_Coverage")

if __name__ == "__main__":
    candidate_a(); candidate_b(); candidate_c()

env = {
    "python": __import__("sys").version,
    "numpy": np.__version__,
    "pandas": pd.__version__,
    "matplotlib": mpl.__version__,
    "figure_width_mm": 180,
    "umap_coordinates_recomputed": False,
    "dog_cells": int(len(dog)),
    "human_cells": int(len(human)),
}
(OUT / "SOFTWARE_ENVIRONMENT_REPRODUCTION.json").write_text(json.dumps(env, indent=2), encoding="utf-8")
print(json.dumps(env))
