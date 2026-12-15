#!/usr/bin/env python3
"""dN/dS across four cestode species pairs (yn00 output from script 44).

a, per-gene dN/dS distributions for the four pairs; b, dN vs dS for S. solidus - S. cotti.
Also writes the filtered per-gene table and the omega > 1 candidate list.

Usage: python3 plot_dnds_pairwise.py [dnds_dir] [-o Fig_dnds_pairwise.pdf]
Expects <dnds_dir>/yn00_<set>.tsv for the four sets below.
"""
import argparse, csv, statistics as st
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FOCAL, DIPH, CYCL = "#C44E47", "#8B5279", "#00897B"
ORDER = ["A_sol_cot", "A_spir_spro", "A_emul_egra", "A_tsol_tmul"]
LAB = {"A_sol_cot": ("$\\it{S.\\ solidus}$ -\n$\\it{S.\\ cotti}$", FOCAL),
       "A_spir_spro": ("$\\it{Spirometra}$ sp. Aus1 -\n$\\it{Sparganum\\ proliferum}$", DIPH),
       "A_emul_egra": ("$\\it{E.\\ multilocularis}$ -\n$\\it{E.\\ granulosus}$", CYCL),
       "A_tsol_tmul": ("$\\it{T.\\ solium}$ -\n$\\it{T.\\ multiceps}$", CYCL)}
MINCOD, DSLO, DSHI, WMAX = 100, 0.01, 2.0, 10


def load(p):
    rows = []
    with open(p) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                for k in ("dN", "dS", "omega", "Protein_identity"): r[k] = float(r[k])
                r["Aligned_codons"] = int(r["Aligned_codons"])
            except ValueError:
                continue
            if (r["Status"] == "ok" and r["Aligned_codons"] >= MINCOD
                    and DSLO <= r["dS"] <= DSHI and r["dN"] >= 0 and r["omega"] < WMAX):
                rows.append(r)
    return rows


def kde(x, grid):
    x = np.asarray(x); n = len(x)
    s = min(x.std(ddof=1), (np.percentile(x, 75) - np.percentile(x, 25)) / 1.349)
    bw = 0.9 * s * n ** -0.2
    return np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2).sum(1) / (n * bw * np.sqrt(2 * np.pi))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dnds_dir", nargs="?", type=Path, default=Path(__file__).parent / "dnds")
    ap.add_argument("-o", "--out", type=Path, default=Path(__file__).parent / "Fig_dnds_pairwise.pdf")
    a = ap.parse_args()
    filt = {k: load(a.dnds_dir / f"yn00_{k}.tsv") for k in ORDER}
    for k in ORDER:
        w = [r["omega"] for r in filt[k]]
        print(f"{k:14} n={len(w):5} median omega={st.median(w):.3f} omega>1: {sum(x > 1 for x in w)}")

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.labelsize": 9,
                         "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out",
                         "axes.titlelocation": "left", "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})
    fig = plt.figure(figsize=(7.6, 3.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.08], wspace=0.26)

    axa = fig.add_subplot(gs[0]); grid = np.linspace(0, 1.2, 400); ticks, tlabs, tcols = [], [], []
    for i, k in enumerate(ORDER):
        w = np.array([r["omega"] for r in filt[k]]); d = kde(w[w <= 1.2], grid)
        d = d / d.max() * 0.80; y = len(ORDER) - 1 - i
        lab, col = LAB[k]; focal = k == "A_sol_cot"
        axa.fill_between(grid, y, y + d, color=col, alpha=0.45 if focal else 0.25, lw=0, zorder=2 + i)
        axa.plot(grid, y + d, color=col, lw=1.4 if focal else 0.9, zorder=2 + i)
        med = float(np.median(w))
        axa.plot([med, med], [y, y + np.interp(med, grid, d)], color=col, lw=0.9, ls=(0, (2, 1.5)), zorder=9)
        axa.text(1.17, y + 0.44, f"median {med:.2f}\nn = {len(w):,}", va="center", ha="right",
                 fontsize=7, color="#6B6B6B", zorder=10, linespacing=1.4)
        ticks.append(y + 0.30); tlabs.append(lab); tcols.append(col)
    axa.set_xlim(0, 1.2); axa.set_ylim(-0.12, len(ORDER) - 0.05)
    axa.set_xlabel("$d_\\mathrm{N}/d_\\mathrm{S}$ per gene")
    axa.set_yticks(ticks); axa.set_yticklabels(tlabs, fontsize=7.5, linespacing=1.35)
    for t, c, k in zip(axa.get_yticklabels(), tcols, ORDER):
        t.set_color(c)
        if k == "A_sol_cot": t.set_fontweight("bold")
    axa.tick_params(axis="y", length=0); axa.spines["left"].set_visible(False)
    axa.set_title("Within-pair divergence")

    axb = fig.add_subplot(gs[1])
    dS = np.array([r["dS"] for r in filt["A_sol_cot"]]); dN = np.array([r["dN"] for r in filt["A_sol_cot"]])
    hi, nz = dN > dS, dN > 0
    axb.scatter(dS[~hi & nz], dN[~hi & nz], s=3, color="#BDBDBD", lw=0, alpha=0.5, zorder=2, rasterized=True)
    axb.scatter(dS[hi & nz], dN[hi & nz], s=8, color=FOCAL, lw=0, zorder=4)
    for om, ls in ((1.0, "-"), (0.5, (0, (4, 2))), (0.1, (0, (1, 2)))):
        axb.plot([0.008, 2.5], [om * 0.008, om * 2.5], color="#6B6B6B", lw=0.7, ls=ls, zorder=3)
        axb.text(1.7, om * 1.7 * 1.22, f"$\\omega$ = {om:g}", fontsize=7, color="#6B6B6B",
                 va="bottom", ha="right", zorder=5,
                 bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
    axb.set_xscale("log"); axb.set_yscale("log")
    axb.set_xlim(0.008, 2.5); axb.set_ylim(0.0005, 3.0)
    axb.set_xticks([0.01, 0.1, 1]); axb.set_xticklabels(["0.01", "0.1", "1"])
    axb.set_yticks([0.001, 0.01, 0.1, 1]); axb.set_yticklabels(["0.001", "0.01", "0.1", "1"])
    axb.set_xlabel("$d_\\mathrm{S}$"); axb.set_ylabel("$d_\\mathrm{N}$")
    axb.set_title("$\\it{S.\\ solidus}$ - $\\it{S.\\ cotti}$")
    axb.text(0.03, 0.95, f"{int(hi.sum())} genes\nwith $\\omega$ > 1", transform=axb.transAxes,
             fontsize=7.5, color=FOCAL, va="top", ha="left", linespacing=1.4)
    for ax, L, dx in ((axa, "a", -0.26), (axb, "b", -0.16)):
        ax.text(dx, 1.02, L, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.savefig(a.out); print("->", a.out)

    with open(a.dnds_dir / "yn00_filtered_all_pairs.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Pair", "Orthogroup", "Seq1", "Seq2", "Aligned_codons", "Protein_identity", "dN", "dS", "omega"])
        for k in ORDER:
            for r in filt[k]:
                w.writerow([k, r["Orthogroup"], r["Seq1"], r["Seq2"], r["Aligned_codons"],
                            r["Protein_identity"], r["dN"], r["dS"], r["omega"]])
    cand = sorted([r for r in filt["A_sol_cot"] if r["omega"] > 1], key=lambda r: -r["omega"])
    with open(a.dnds_dir / "Ssol_Scot_omega_gt1.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Orthogroup", "S_solidus", "S_cotti", "Aligned_codons", "Protein_identity", "dN", "dS", "omega"])
        for r in cand:
            w.writerow([r["Orthogroup"], r["Seq1"].split("|")[1], r["Seq2"].split("|")[1], r["Aligned_codons"],
                        r["Protein_identity"], r["dN"], r["dS"], round(r["omega"], 3)])
    print(len(cand), "genes with omega > 1")


if __name__ == "__main__":
    main()
