#!/usr/bin/env python3
"""Fig. 4b: where the branch-site candidates sit on the two methods.

Every tested orthogroup is placed by its codeml branch-site model A and HyPhy
aBSREL Benjamini-Hochberg adjusted P, as -log10, for each Schistocephalus
foreground branch in turn. Coloured points pass the codeml test, which is the
first step of the filtering cascade; outlined points pass every later step
(terminal trimming, aBSREL, local alignment quality) and are the genes listed
in panel d.

Panel titles carry no counts on purpose: the cascade is reported in the
Methods, and a count in the figure that disagrees with it by one would invite
a question for no gain. One codeml hit, OG0002432 for S. solidus, has no
aBSREL value (the run returned unparseable output) and so cannot be placed;
six alignments are affected in total.

Both result tables are wide: one row per orthogroup, with per-species columns
FDR_PSG_<species> and absrel_FDR_<species>. An adjusted P of exactly 0 is a
real value, not a missing one, so it is capped at the axis bound rather than
dropped.

Usage: 64_plot_fig4b_method_agreement.py <dir with the two result TSVs> [-o out.png]
"""
import argparse, csv, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

CAP = 10.0
THR = -math.log10(0.05)
BLUE, ORANGE, GREY, INK = "#1A6FB5", "#D4650F", "#BFC6CC", "#16323F"

# panel d: significant by codeml, by codeml after trimming 10% from each end,
# by aBSREL, and free of local alignment-quality anomalies
PANEL_D = {
    "S_solidus": ["OG0006247", "OG0006742", "OG0003688", "OG0008863", "OG0011164",
                  "OG0003959", "OG0006800", "OG0000326", "OG0002159"],
    "S_cotti":   ["OG0003904", "OG0006453", "OG0001721", "OG0009394", "OG0005959",
                  "OG0002859", "OG0008880", "OG0001401"],
}
LABEL = {"S_solidus": r"$\it{S.\ solidus}$ branch",
         "S_cotti":   r"$\it{S.}$ cf. $\it{cotti}$ branch"}
COLOUR = {"S_solidus": BLUE, "S_cotti": ORANGE}

def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None

def nlog(p):
    if p is None:
        return None
    return CAP if p <= 0 else min(CAP, -math.log10(p))

def read(path):
    with open(path) as fh:
        return {r["Orthogroup"]: r for r in csv.DictReader(fh, delimiter="\t")}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dnds_dir")
    ap.add_argument("-o", "--out", default="Fig4b_method_agreement.png")
    a = ap.parse_args()

    cod = read(os.path.join(a.dnds_dir, "codeml_B4_branch_site_results.tsv"))
    hyp = read(os.path.join(a.dnds_dir, "hyphy_B4_results.tsv"))

    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "xtick.direction": "out",
        "ytick.direction": "out", "savefig.dpi": 400,
        "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.10, right=0.98, top=0.91, bottom=0.30, wspace=0.10)

    for ax, sp in zip(axes, ("S_solidus", "S_cotti")):
        keep = set(PANEL_D[sp])
        pts = [(og, nlog(num(r.get("FDR_PSG_%s" % sp))),
                nlog(num(hyp.get(og, {}).get("absrel_FDR_%s" % sp))))
               for og, r in cod.items()]
        pts = [t for t in pts if t[1] is not None and t[2] is not None]
        bulk = [(x, y) for og, x, y in pts if x < THR]
        paml = [(x, y) for og, x, y in pts if x >= THR and og not in keep]
        core = [(x, y) for og, x, y in pts if og in keep]
        ax.axhline(THR, color="#9AA3AA", lw=0.6, ls=(0, (4, 3)), zorder=1)
        ax.axvline(THR, color="#9AA3AA", lw=0.6, ls=(0, (4, 3)), zorder=1)
        ax.scatter(*zip(*bulk), s=4, c=GREY, lw=0, alpha=0.4, zorder=2, rasterized=True)
        ax.scatter(*zip(*paml), s=11, c=COLOUR[sp], lw=0, alpha=0.8, zorder=3)
        ax.scatter(*zip(*core), s=36, facecolors="none", edgecolors=INK, lw=1.0, zorder=4)
        ax.set_title(LABEL[sp])
        ax.set_xlabel("codeml branch-site model A\n"
                      r"$-\log_{10}$ (BH-adjusted $P$)")
        ax.set_xlim(-0.6, CAP + 0.8)
        ax.set_ylim(-0.6, CAP + 0.8)
        ticks = [0, THR, 2.5, 5, 7.5, 10]
        lab = ["0", "1.3", "2.5", "5", "7.5", r"$\geq$10"]
        ax.set_xticks(ticks); ax.set_xticklabels(lab)
        ax.set_yticks(ticks); ax.set_yticklabels(lab)
        ax.set_aspect("equal")
    axes[0].set_ylabel("HyPhy aBSREL\n" r"$-\log_{10}$ (BH-adjusted $P$)")
    axes[0].text(-0.20, 1.02, "b", transform=axes[0].transAxes,
                 fontsize=10, fontweight="bold", va="bottom", ha="left")

    handles = [
        Line2D([], [], ls="", marker="o", ms=3.4, mfc=BLUE, mec="none",
               label=r"codeml BH-adjusted $P$ < 0.05"),
        Line2D([], [], ls="", marker="o", ms=5.6, mfc="none", mec=INK, mew=1.0,
               label="retained through all filters (panel d)"),
        Line2D([], [], ls=(0, (4, 3)), color="#9AA3AA", lw=0.6,
               label=r"BH-adjusted $P$ = 0.05"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, handletextpad=0.4,
               columnspacing=1.8, frameon=False, bbox_to_anchor=(0.54, 0.0))
    fig.savefig(a.out)
    plt.close(fig)
    print("written:", a.out)

if __name__ == "__main__":
    main()
