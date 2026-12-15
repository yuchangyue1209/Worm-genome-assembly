#!/usr/bin/env python3
"""Fig. 3a: copy numbers of gene families expanded in Schistocephalus.

Reads Supplementary Table S4 (Table_S4_CAFE_families_v2.tsv) and draws a heatmap of
OrthoFinder protein counts in 11 cestodes for families expanded on the ancestral
Schistocephalus branch (family-wide P < 0.05, high copy number in both species) or on
the S. solidus / S. cotti terminal branch (family-wide P < 0.01).

Usage:
    python3 plot_fig3a_expanded_families.py Table_S4_CAFE_families_v2.tsv [-o Fig3a_expanded_families.pdf]
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Rectangle

# column groups: (header, [(orthogroup, label), ...])
GROUPS = [
    (r"$\it{Schistocephalus}$ lineage", [
        ("OG0000068", "Unannotated"),
        ("OG0000264", "Unannotated"),
        ("OG0000546", "EMG1"),
        ("OG0001042", "Unannotated"),
    ]),
    (r"$\it{S.\ solidus}$", [
        ("OG0001937", "CRAL-TRIO"),
    ]),
    (r"$\it{S.\ cotti}$", [
        ("OG0000875", "Tctex-1-like"),
        ("OG0000880", "CHORD/CS"),
        ("OG0000999", "RNR small\nsubunit"),
    ]),
]
# rows top to bottom (same order as the original Fig. 3a); Table S4 column -> label
SPECIES = [
    ("E. gra", r"$\it{E.\ granulosus}$"),
    ("E. mul", r"$\it{E.\ multilocularis}$"),
    ("T. mul", r"$\it{T.\ multiceps}$"),
    ("T. sol", r"$\it{T.\ solium}$"),
    ("H. mic", r"$\it{H.\ microstoma}$"),
    ("S. cot", r"$\it{S.\ cotti}$"),
    ("S. sol", r"$\it{S.\ solidus}$"),
    ("D. lat", r"$\it{D.\ latus}$"),
    ("L. int", r"$\it{L.\ intestinalis}$"),
    ("S. pro", r"$\it{Sparganum\ proliferum}$"),
    ("Spir", r"$\it{Spirometra}$ sp. Aus1"),
]
FOCAL = {"S. cot", "S. sol"}
GAP = 0.35  # horizontal gap between column groups, in cell widths


def read_counts(path):
    counts = {}
    with open(path) as h:
        for r in csv.DictReader(h, delimiter="\t"):
            counts[r["Orthogroup"]] = {k: int(r[k]) for k, _ in SPECIES}
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table", type=Path)
    ap.add_argument("-o", "--out", type=Path, default=Path("Fig3a_expanded_families_v2.pdf"))
    a = ap.parse_args()
    counts = read_counts(a.table)

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8, "pdf.fonttype": 42,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})
    cols, xs, x = [], [], 0.0
    spans = []
    for header, fams in GROUPS:
        start = x
        for og, lab in fams:
            cols.append((og, lab)); xs.append(x); x += 1
        spans.append((header, start, x))
        x += GAP

    vmax = max(counts[og][sp] for og, _ in cols for sp, _ in SPECIES)
    norm = PowerNorm(gamma=0.5, vmin=0, vmax=vmax)
    cmap = plt.get_cmap("Blues")
    fig, ax = plt.subplots(figsize=(5.2, 3.9))
    ny = len(SPECIES)
    for j, (og, _) in enumerate(cols):
        for i, (sp, _) in enumerate(SPECIES):
            v = counts[og][sp]
            y = ny - 1 - i
            ax.add_patch(Rectangle((xs[j], y), 1, 1, facecolor=cmap(0.08 + 0.92 * norm(v)),
                                   edgecolor="white", linewidth=0.8))
            ax.text(xs[j] + 0.5, y + 0.5, str(v), ha="center", va="center", fontsize=7,
                    color="white" if norm(v) > 0.45 else "black")
    # outline focal species rows within each group
    for sp_i, (sp, _) in enumerate(SPECIES):
        if sp in FOCAL:
            y = ny - 1 - sp_i
            for _, s, e in spans:
                ax.add_patch(Rectangle((s, y), e - s, 1, fill=False, edgecolor="#333333", linewidth=0.9))
    # group headers
    for header, s, e in spans:
        ax.plot([s + 0.05, e - 0.05], [ny + 0.25, ny + 0.25], color="#333333", linewidth=0.8)
        ax.text((s + e) / 2, ny + 0.4, header, ha="center", va="bottom", fontsize=8)
    ax.set_xlim(-0.05, x - GAP + 0.05)
    ax.set_ylim(-0.05, ny + 1.3)
    ax.set_yticks([ny - 1 - i + 0.5 for i in range(ny)])
    ax.set_yticklabels([lab for _, lab in SPECIES], fontsize=7)
    ax.set_xticks([xx + 0.5 for xx in xs])
    ax.set_xticklabels([f"{lab}\n{og}" for og, lab in cols], fontsize=7, rotation=90)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.savefig(a.out)
    print("->", a.out)


if __name__ == "__main__":
    main()
