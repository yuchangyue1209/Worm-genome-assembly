#!/usr/bin/env python3
"""Supplementary Fig. S4: predicted secretomes.
a, classical secretome size, proteome fraction and MEROPS matches for 11 cestodes;
b, MEROPS peptidase and inhibitor families in S. solidus and S. cotti.

Usage: python3 plot_figS4_secretome.py <secretome_uniform11 dir> [-o FigS4_secretome.pdf]
"""
import argparse, csv
from collections import Counter
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SOL, COT, DIPH, CYCL = "#C44E47", "#E88B26", "#8B5279", "#00897B"
PROT, INHIB = "#4878A0", "#C4A063"
ORDER = ["S_solidus", "S_cotti", "L_intestinalis", "D_latus", "Spirometra_Aus1", "S_proliferum",
         "E_multilocularis", "H_microstoma", "E_granulosus", "T_solium", "T_multiceps"]
LAB = {"S_solidus": r"$\it{S.\ solidus}$", "S_cotti": r"$\it{S.\ cotti}$", "L_intestinalis": r"$\it{L.\ intestinalis}$",
       "D_latus": r"$\it{D.\ latus}$", "Spirometra_Aus1": r"$\it{Spirometra}$ sp. Aus1",
       "S_proliferum": r"$\it{Sparganum\ proliferum}$", "E_multilocularis": r"$\it{E.\ multilocularis}$",
       "H_microstoma": r"$\it{H.\ microstoma}$", "E_granulosus": r"$\it{E.\ granulosus}$",
       "T_solium": r"$\it{T.\ solium}$", "T_multiceps": r"$\it{T.\ multiceps}$"}


def col(sp):
    return SOL if sp == "S_solidus" else COT if sp == "S_cotti" else DIPH if ORDER.index(sp) < 6 else CYCL


def read(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("d", type=Path)
    ap.add_argument("-o", "--out", type=Path, default=Path("FigS4_secretome.pdf")); a = ap.parse_args()
    summ = {r["Species"]: r for r in read(a.d / "secretome_summary.tsv")}
    mer = {r["Species"]: r for r in read(a.d / "merops_confirmed_secretome_summary_all_species.tsv")}
    ann = read(a.d / "merops_confirmed_secretome_annotations_all_species.tsv")

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8.5, "axes.labelsize": 10.5, "xtick.labelsize": 9, "ytick.labelsize": 9.5, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                         "ytick.major.width": 0.6, "xtick.direction": "out", "ytick.direction": "out",
                         "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 400, "savefig.bbox": "tight"})
    fig = plt.figure(figsize=(7.2, 10.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.75], hspace=0.32)
    top = gs[0].subgridspec(1, 3, wspace=0.24)
    y = list(range(len(ORDER)))
    n_cls = [int(summ[s]["Classical_secretome"]) for s in ORDER]
    frac = [100 * int(summ[s]["Classical_secretome"]) / int(summ[s]["Primary_proteins"]) for s in ORDER]
    pr = [int(mer[s]["Protease"]) for s in ORDER]; inh = [int(mer[s]["Protease_inhibitor"]) for s in ORDER]
    cols = [col(s) for s in ORDER]

    ax1 = fig.add_subplot(top[0]); ax2 = fig.add_subplot(top[1], sharey=ax1); ax3 = fig.add_subplot(top[2], sharey=ax1)
    ax1.barh(y, n_cls, color=cols, height=0.7, zorder=2)
    for yi, v in zip(y, n_cls): ax1.text(v + 18, yi, str(v), va="center", fontsize=7.5)
    ax1.set_xlim(0, 980); ax1.set_xticks([0, 300, 600, 900]); ax1.set_xlabel("Secreted proteins")
    ax1.set_yticks(y); ax1.set_yticklabels([LAB[s] for s in ORDER])
    for t, s in zip(ax1.get_yticklabels(), ORDER): t.set_color(col(s))

    ax2.barh(y, frac, color=cols, height=0.7, zorder=2)
    for yi, v in zip(y, frac): ax2.text(v + 0.12, yi, f"{v:.1f}%", va="center", fontsize=7.5)
    ax2.set_xlim(0, 9.2); ax2.set_xticks([0, 2, 4, 6, 8]); ax2.set_xlabel("% of protein set")
    ax2.tick_params(axis="y", left=False, labelleft=False)

    ax3.barh(y, pr, color=PROT, height=0.7, label="Peptidase", zorder=2)
    ax3.barh(y, inh, left=pr, color=INHIB, height=0.7, label="Inhibitor", zorder=2)
    for yi, p, i in zip(y, pr, inh):
        ax3.text(p + i + 5, yi, str(p + i), va="center", fontsize=7.5)
    ax3.set_xlim(0, 255); ax3.set_xlabel("MEROPS matches")
    ax3.tick_params(axis="y", left=False, labelleft=False)
    ax3.legend(frameon=False, fontsize=7.5, loc="lower right", handlelength=1.0, borderaxespad=0)
    for ax, band in ((ax1, None), (ax2, None), (ax3, None)):
        for yi, bc in ((0, "#F8ECEB"), (1, "#FDF3E9")):
            ax.axhspan(yi - 0.45, yi + 0.45, color=bc, zorder=0, lw=0)
    ax1.set_ylim(len(ORDER) - 0.4, -0.6)
    for ax in (ax1, ax2, ax3): ax.spines["left"].set_visible(ax is ax1)
    ax1.text(-0.86, 1.04, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # b
    bot = gs[1].subgridspec(1, 2, wspace=0.35)
    for k, (cls, title) in enumerate([("Protease", "Peptidase families"), ("Protease_inhibitor", "Inhibitor families")]):
        c = {sp: Counter(r["MEROPS_family"] for r in ann if r["Species"] == sp and r["MEROPS_class"] == cls)
             for sp in ("S_solidus", "S_cotti")}
        fams = sorted(set(c["S_solidus"]) | set(c["S_cotti"]),
                      key=lambda f: (-max(c["S_solidus"][f], c["S_cotti"][f]), -c["S_solidus"][f], f))
        ax = fig.add_subplot(bot[k]); yy = list(range(len(fams))); h = 0.38
        for off, sp, cc in ((-h / 2, "S_solidus", SOL), (h / 2, "S_cotti", COT)):
            vals = [c[sp][f] for f in fams]
            ax.barh([v + off for v in yy], vals, height=h, color=cc, label=LAB[sp])
            for yi, v in zip(yy, vals):
                if v: ax.text(v + 0.25, yi + off, str(v), va="center", fontsize=7)
        ax.set_yticks(yy); ax.set_yticklabels(fams); ax.set_ylim(len(fams) - 0.4, -0.6)
        ax.set_xlabel("Secreted proteins"); ax.set_title(title, loc="left", fontsize=10.5, pad=4)
        ax.set_xlim(0, max(max(c["S_solidus"].values()), max(c["S_cotti"].values())) * 1.15)
        if k == 0:
            ax.text(-0.26, 1.04, "b", transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom")
        else:
            ax.legend(frameon=False, fontsize=7.5, loc="lower right", borderaxespad=0)
        print(title, len(fams), "families; S.sol", sum(c["S_solidus"].values()), "S.cot", sum(c["S_cotti"].values()))
    fig.savefig(a.out); fig.savefig(a.out.with_suffix(".png"), dpi=200); plt.close(fig); print("->", a.out)


if __name__ == "__main__":
    main()
