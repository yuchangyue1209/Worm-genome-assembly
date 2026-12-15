#!/usr/bin/env python3
"""CRAL-TRIO (OG0001937) lineage from the 102-sequence homolog tree, drawn as a cladogram (branch lengths not to scale).

Extracts the smallest clade that contains all OG0001937 Schistocephalus members together
with their diphyllobothriidean and H. microstoma homologues, and draws it with branch
UFBoot >= 70 shown.

Usage: python3 plot_fig3_CRALTRIO_subtree.py OG0001937_homologs.treefile [-o Fig3_CRALTRIO_subtree.pdf]
"""
import argparse, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SOL, COT, OTHER = "#0072B2", "#D55E00", "#555555"
LAB = {"S_solidus": "S. solidus", "S_cotti": "S. cotti", "S_proliferum": "Sparganum proliferum",
       "H_microstoma": "H. microstoma"}
OG1937 = {"S_solidus|g4091.t1", "S_solidus|g4092.t1", "S_solidus|g4094.t1", "S_solidus|g4095.t2",
          "S_solidus|g4096.t1", "S_solidus|g4098.t1", "S_solidus|g4099.t1",
          "S_cotti|g4186.t1", "S_cotti|g4187.t1"}


def parse(s):
    s = s.strip().rstrip(";"); pos = 0
    def node():
        nonlocal pos
        n = {"children": [], "name": "", "support": None, "len": 0.0}
        if s[pos] == "(":
            pos += 1
            while True:
                n["children"].append(node())
                if s[pos] == ",": pos += 1; continue
                if s[pos] == ")": pos += 1; break
        m = re.match(r"[^,():;]*", s[pos:]); lab = m.group(0); pos += len(lab)
        if s[pos:pos + 1] == ":":
            pos += 1; m = re.match(r"[0-9.eE+-]+", s[pos:]); n["len"] = float(m.group(0)); pos += len(m.group(0))
        if n["children"]: n["support"] = float(lab) if lab else None
        else: n["name"] = lab
        return n
    return node()


def tips(n):
    return [n["name"]] if not n["children"] else [t for c in n["children"] for t in tips(c)]


def smallest_clade(n, need):
    for c in n["children"]:
        if need <= set(tips(c)):
            return smallest_clade(c, need)
    return n


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("tree", type=Path)
    ap.add_argument("-o", "--out", type=Path, default=Path("Fig3_CRALTRIO_subtree.pdf"))
    a = ap.parse_args()
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8, "pdf.fonttype": 42,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})
    t = parse(a.tree.read_text())
    need = OG1937 | {"H_microstoma|HmN_003004950"}
    sub = smallest_clade(t, need)
    sub["len"] = 0.0
    # put the H. microstoma outgroup first
    sub["children"].sort(key=lambda c: 0 if c["children"] == [] else 1)

    # cladogram: internal nodes at depth, tips aligned on the right (branch lengths not to scale)
    ys, xs, cnt = {}, {}, [0]
    def height(n):
        return 0 if not n["children"] else 1 + max(height(c) for c in n["children"])
    D = height(sub)
    def lay(n, depth):
        xs[id(n)] = depth if n["children"] else D
        if not n["children"]:
            ys[id(n)] = cnt[0]; cnt[0] += 1; return ys[id(n)]
        cy = [lay(c, depth + 1) for c in n["children"]]
        ys[id(n)] = (min(cy) + max(cy)) / 2; return ys[id(n)]
    lay(sub, 0)
    xmax = D; ntip = cnt[0]

    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    def draw(n):
        x, y = xs[id(n)], ys[id(n)]
        if n["children"]:
            cys = [ys[id(c)] for c in n["children"]]
            ax.plot([x, x], [min(cys), max(cys)], color="black", lw=0.8)
            for c in n["children"]:
                ax.plot([x, xs[id(c)]], [ys[id(c)]] * 2, color="black", lw=0.8); draw(c)
            if n is not sub and n["support"] is not None and n["support"] >= 70:
                ax.text(x - 0.08, y - 0.15, f"{n['support']:.0f}", ha="right", va="bottom", fontsize=6.5,
                        color="#333333", bbox=dict(facecolor="white", edgecolor="none", pad=0.3))
        else:
            sp, pid = n["name"].split("|", 1)
            col = SOL if sp == "S_solidus" else COT if sp == "S_cotti" else OTHER
            ax.plot(x, y, "o", ms=3.2, color=col, zorder=3)
            gid = pid.replace(".t1", "").replace(".t2", "")
            lab = (r"$\it{Spirometra}$ sp. Aus1" if sp == "Spirometra_Aus1"
                   else "$\\it{" + LAB[sp].replace(" ", "\\ ") + "}$")
            ax.text(x + xmax * 0.02, y, f"{lab} {gid}", va="center", ha="left", fontsize=7, color=col,
                    clip_on=False)
    draw(sub)
    ax.set_xlim(-0.2, D + 0.2)
    ax.set_ylim(ntip - 0.4, -0.6)
    ax.axis("off")
    fig.savefig(a.out); print("->", a.out, "tips:", ntip)


if __name__ == "__main__":
    main()
