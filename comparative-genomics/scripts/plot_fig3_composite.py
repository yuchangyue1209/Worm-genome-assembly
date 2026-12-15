#!/usr/bin/env python3
"""Fig. 3 composite (180 mm wide): a copy-number heatmap, b OG0001042 gene tree with
RNA-seq depth, c CRAL-TRIO (OG0001937) clade from the 102-homologue tree.

Reuses the parsing and data code of the three panel scripts, which must sit in the
same folder as this file:
  plot_fig3a_expanded_families_v2.py, plot_fig3b_OG0001042_tree.py,
  plot_fig3_CRALTRIO_subtree.py

Usage:
  python3 plot_fig3_composite.py --table Table_S4_CAFE_families_v3.tsv \
      --tree-b OG0001042.treefile --tree-c OG0001937_homologs.treefile [-o Fig3_composite.pdf]
"""
import argparse
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), HERE / name)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


A = load("plot_fig3a_expanded_families_v2.py")
B = load("plot_fig3b_OG0001042_tree.py")
C = load("plot_fig3_CRALTRIO_subtree.py")

SOL, COT, OTHER = "#0072B2", "#D55E00", "#555555"
FS, FS_SMALL = 7, 6.5
SHORT = {"S_solidus": "S. solidus", "S_cotti": "S. cotti", "S_proliferum": "Sparganum proliferum",
         "Spirometra_Aus1": "Spirometra", "H_microstoma": "H. microstoma", "T_solium": "T. solium",
         "E_granulosus": "E. granulosus", "E_multilocularis": "E. multilocularis"}


def it(sp):
    return "$\\it{" + SHORT[sp].replace(" ", "\\ ") + "}$" + (" sp. Aus1" if sp == "Spirometra_Aus1" else "")


def tip_label(name):
    sp, pid = name.split("|", 1)
    col = SOL if sp == "S_solidus" else COT if sp == "S_cotti" else OTHER
    gid = pid.split(".t")[0] if sp in ("S_solidus", "S_cotti") else ""
    return (f"{it(sp)} {gid}".strip(), col)


def panel_heatmap(ax, counts):
    cols, xs, x, spans = [], [], 0.0, []
    for header, fams in A.GROUPS:
        start = x
        for og, lab in fams:
            cols.append((og, lab)); xs.append(x); x += 1
        spans.append((header, start, x)); x += A.GAP
    vmax = max(counts[og][sp] for og, _ in cols for sp, _ in A.SPECIES)
    norm = PowerNorm(gamma=0.5, vmin=0, vmax=vmax); cmap = plt.get_cmap("Blues")
    ny = len(A.SPECIES)
    for j, (og, _) in enumerate(cols):
        for i, (sp, _) in enumerate(A.SPECIES):
            v = counts[og][sp]; y = ny - 1 - i
            ax.add_patch(Rectangle((xs[j], y), 1, 1, facecolor=cmap(0.08 + 0.92 * norm(v)),
                                   edgecolor="white", linewidth=0.8))
            ax.text(xs[j] + 0.5, y + 0.5, str(v), ha="center", va="center", fontsize=FS_SMALL,
                    color="white" if norm(v) > 0.45 else "black")
    for i, (sp, _) in enumerate(A.SPECIES):
        if sp in A.FOCAL:
            y = ny - 1 - i
            for _, s, e in spans:
                ax.add_patch(Rectangle((s, y), e - s, 1, fill=False, edgecolor="#333333", linewidth=0.9))
    for header, s, e in spans:
        ax.plot([s + 0.05, e - 0.05], [ny + 0.25, ny + 0.25], color="#333333", lw=0.8)
        ax.text((s + e) / 2, ny + 0.4, header, ha="center", va="bottom", fontsize=FS)
    ax.set_xlim(-0.05, x - A.GAP + 0.05); ax.set_ylim(-0.05, ny + 1.2)
    ax.set_yticks([ny - 1 - i + 0.5 for i in range(ny)])
    ax.set_yticklabels([lab for _, lab in A.SPECIES], fontsize=FS)
    ax.set_xticks([xx + 0.5 for xx in xs])
    ax.set_xticklabels([f"{lab}\n{og}" for og, lab in cols], fontsize=FS_SMALL - 0.5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def layout(t):
    ys, xs, cnt = {}, {}, [0]
    def h(n):
        return 0 if not n["children"] else 1 + max(h(c) for c in n["children"])
    D = h(t)
    def lay(n, d):
        xs[id(n)] = d if n["children"] else D
        if not n["children"]:
            ys[id(n)] = cnt[0]; cnt[0] += 1; return ys[id(n)]
        cy = [lay(c, d + 1) for c in n["children"]]
        ys[id(n)] = (min(cy) + max(cy)) / 2; return ys[id(n)]
    lay(t, 0)
    return ys, xs, D, cnt[0]


def draw_tree(ax, t, label_pad=0.25, label_room=4.2):
    ys, xs, D, ntip = layout(t)
    leaves = []
    def draw(n):
        x, y = xs[id(n)], ys[id(n)]
        if n["children"]:
            cys = [ys[id(c)] for c in n["children"]]
            ax.plot([x, x], [min(cys), max(cys)], color="black", lw=0.8)
            for c in n["children"]:
                ax.plot([x, xs[id(c)]], [ys[id(c)]] * 2, color="black", lw=0.8); draw(c)
            if n is not t and n.get("support") is not None and n["support"] >= 70:
                ax.text(x - 0.08, y - 0.12, f"{n['support']:.0f}", ha="right", va="bottom", fontsize=FS_SMALL - 0.5,
                        color="#333333", bbox=dict(facecolor="white", edgecolor="none", pad=0.2))
        else:
            lab, col = tip_label(n["name"])
            ax.plot(x, y, "o", ms=3.0, color=col, zorder=3)
            ax.text(x + label_pad, y, lab, va="center", ha="left", fontsize=FS_SMALL, color=col, clip_on=False)
            leaves.append((n["name"], y))
    draw(t)
    ax.set_xlim(-0.2, D + label_room); ax.set_ylim(ntip - 0.4, -0.6); ax.axis("off")
    return leaves, ntip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--tree-b", type=Path, required=True)
    ap.add_argument("--tree-c", type=Path, required=True)
    ap.add_argument("-o", "--out", type=Path, default=Path("Fig3_composite.pdf"))
    a = ap.parse_args()
    plt.rcParams.update({"font.family": "sans-serif", "font.size": FS, "pdf.fonttype": 42,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})

    fig = plt.figure(figsize=(7.2, 6.4))
    # a: heatmap
    axa = fig.add_axes([0.17, 0.57, 0.80, 0.38])
    panel_heatmap(axa, A.read_counts(a.table))
    # b: OG0001042 tree + RNA bars
    tb = B.parse(a.tree_b.read_text())
    dip = {x for x in B.tips(tb) if x.split("|")[0] in ("S_solidus", "S_cotti", "S_proliferum", "Spirometra_Aus1")}
    tb = B.reroot(tb, dip)
    axb = fig.add_axes([0.0, 0.03, 0.40, 0.44])
    leaves, ntip = draw_tree(axb, tb, label_room=4.0)
    axr = fig.add_axes([0.42, 0.03, 0.09, 0.44])
    for name, y in leaves:
        pid = name.split("|", 1)[1]
        if pid in B.RNA:
            axr.barh(y, B.RNA[pid], height=0.6, left=1, color=SOL if name.startswith("S_solidus") else COT)
    axr.set_xscale("log"); axr.set_xlim(1, 1e5); axr.set_ylim(ntip - 0.4, -0.6)
    axr.set_xticks([1e1, 1e3, 1e5]); axr.set_xticklabels(["10", "1k", "100k"], fontsize=FS_SMALL - 0.5)
    axr.set_xlabel("RNA-seq depth", fontsize=FS_SMALL)
    axr.tick_params(axis="y", left=False, labelleft=False)
    for s in ("top", "right", "left"):
        axr.spines[s].set_visible(False)
    # c: CRAL-TRIO clade
    tc = C.parse(a.tree_c.read_text())
    sub = C.smallest_clade(tc, C.OG1937 | {"H_microstoma|HmN_003004950"})
    sub["children"].sort(key=lambda c: 0 if not c["children"] else 1)
    axc = fig.add_axes([0.60, 0.03, 0.27, 0.44])
    draw_tree(axc, sub, label_room=4.4)

    for lab, (x, y) in {"a": (0.0, 0.975), "b": (0.0, 0.495), "c": (0.58, 0.495)}.items():
        fig.text(x, y, lab, fontsize=9, fontweight="bold", va="top")
    fig.text(0.07, 0.495, "OG0001042: expansion before speciation", fontsize=FS, va="top")
    fig.text(0.62, 0.495, "OG0001937 (CRAL-TRIO): expansion in $\\it{S.\\ solidus}$", fontsize=FS, va="top")
    fig.savefig(a.out)
    print("->", a.out)


if __name__ == "__main__":
    main()
