#!/usr/bin/env python3
"""Fig. 3b: gene tree of OG0001042 with RNA-seq depth of the Schistocephalus copies.

The IQ-TREE tree (MAFFT alignment, ModelFinder, 1,000 UFBoot) from
42_expanded_family_trees_v1.sh is rooted between Diphyllobothriidea and
Cyclophyllidea and drawn as a cladogram (branch lengths not to scale).
UFBoot support >= 70 is shown at internal nodes. Mean RNA-seq depth over the CDS
(primary alignments) comes from 41_audit_expanded_families_v1.py (audit v3).

Usage: python3 plot_fig3b_OG0001042_tree.py OG0001042.treefile [-o Fig3b_OG0001042_gene_tree.pdf]
"""
import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SOL, COT, OTHER = "#0072B2", "#D55E00", "#555555"
SPECIES = {
    "S_solidus": "S. solidus", "S_cotti": "S. cotti", "S_proliferum": "Sparganum proliferum",
    "Spirometra_Aus1": "Spirometra sp. Aus1", "H_microstoma": "H. microstoma",
    "T_solium": "T. solium", "E_granulosus": "E. granulosus", "E_multilocularis": "E. multilocularis",
}
# mean RNA-seq depth over CDS (expanded_family_audit_v3)
RNA = {"g4846.t1": 157.8, "g4847.t1": 48520.7, "g4848.t1": 9651.6, "g4849.t1": 266.1, "g4850.t1": 3910.9,
       "g4851.t1": 17.1, "g4852.t1": 882.1, "g4853.t1": 112.1, "g4854.t1": 20.3, "g4855.t1": 15.8}


def parse(s):
    """Minimal Newick parser -> nested dict {name, support, children}."""
    s = s.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        n = {"children": [], "name": "", "support": None}
        if s[pos] == "(":
            pos += 1
            while True:
                n["children"].append(node())
                if s[pos] == ",":
                    pos += 1; continue
                if s[pos] == ")":
                    pos += 1; break
        m = re.match(r"[^,():;]*", s[pos:]); lab = m.group(0); pos += len(lab)
        if s[pos:pos + 1] == ":":
            pos += 1
            m = re.match(r"[0-9.eE+-]+", s[pos:]); pos += len(m.group(0))
        if n["children"]:
            n["support"] = float(lab) if lab else None
        else:
            n["name"] = lab
        return n
    return node()


def tips(n):
    return [n["name"]] if not n["children"] else [t for c in n["children"] for t in tips(c)]


def find_clade(n, wanted):
    if set(tips(n)) == wanted:
        return n
    for c in n["children"]:
        r = find_clade(c, wanted)
        if r:
            return r
    return None


def reroot(tree, ingroup):
    """Root on the branch above the clade whose tip set is `ingroup` (unrooted IQ-TREE output)."""
    adj, sup, ids, parent = {}, {}, {}, {}
    def walk(n, par=None):
        i = id(n); ids[i] = n; adj.setdefault(i, [])
        if par is not None:
            adj[i].append(par); adj[par].append(i); parent[i] = par
            sup[frozenset((i, par))] = n["support"]
        for c in n["children"]:
            walk(c, i)
    walk(tree)
    target = find_clade(tree, ingroup)
    if target is None or id(target) not in parent:
        raise SystemExit("ingroup clade not found below the root")
    par = parent[id(target)]

    def build(i, frm):
        n = ids[i]
        kids = [build(j, i) for j in adj[i] if j != frm]
        if not kids:
            return {"name": n["name"], "children": [], "support": None}
        return {"name": "", "children": kids, "support": sup.get(frozenset((i, frm)))}
    a = build(id(target), par)
    b = build(par, id(target))
    while len(b["children"]) == 1:
        b = b["children"][0]
    a["support"] = sup.get(frozenset((id(target), par)))
    b["support"] = None
    return {"name": "", "children": [b, a], "support": None}


def layout(n, depth, ys, xs, counter=None):
    if counter is None:
        counter = [0]
    if not n["children"]:
        y = counter[0]; counter[0] += 1; ys[id(n)] = y; xs[id(n)] = depth; return y
    cy = [layout(c, depth + 1, ys, xs, counter) for c in n["children"]]
    ys[id(n)] = (min(cy) + max(cy)) / 2; xs[id(n)] = depth
    return ys[id(n)]


def max_depth(n):
    return 0 if not n["children"] else 1 + max(max_depth(c) for c in n["children"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tree", type=Path)
    ap.add_argument("-o", "--out", type=Path, default=Path("Fig3b_OG0001042_gene_tree.pdf"))
    a = ap.parse_args()
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8, "pdf.fonttype": 42,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})

    t = parse(a.tree.read_text())
    dip = {x for x in tips(t) if x.split("|")[0] in ("S_solidus", "S_cotti", "S_proliferum", "Spirometra_Aus1")}
    t = reroot(t, dip)
    ys, xs = {}, {}
    layout(t, 0, ys, xs)
    D = max_depth(t)
    # align tips at the right (cladogram)
    def push(n):
        if not n["children"]:
            xs[id(n)] = D
        for c in n["children"]:
            push(c)
    push(t)
    ntip = len(tips(t))

    fig = plt.figure(figsize=(5.2, 3.6))
    ax = fig.add_axes([0.0, 0.0, 0.74, 1.0])
    axr = fig.add_axes([0.80, 0.0, 0.18, 1.0])

    def draw(n):
        x, y = xs[id(n)], ys[id(n)]
        if n["children"]:
            cys = [ys[id(c)] for c in n["children"]]
            ax.plot([x, x], [min(cys), max(cys)], color="black", lw=0.8)
            for c in n["children"]:
                ax.plot([x, xs[id(c)]], [ys[id(c)]] * 2, color="black", lw=0.8)
                draw(c)
            if n["support"] is not None and n["support"] >= 70 and n is not t:
                ax.text(x - 0.08, y + 0.18, f"{n['support']:.0f}", ha="right", va="bottom", fontsize=6.5,
                        color="#333333", bbox=dict(facecolor="white", edgecolor="none", pad=0.3))
        else:
            sp, pid = n["name"].split("|", 1)
            col = SOL if sp == "S_solidus" else COT if sp == "S_cotti" else OTHER
            ax.plot(x, y, "o", ms=3.5, color=col, zorder=3)
            gid = pid.replace(".t1", "")
            ax.text(x + 0.25, y, rf"$\it{{{SPECIES[sp].replace(' ', chr(92) + ' ')}}}$ {gid}"
                    if sp not in ("Spirometra_Aus1",) else rf"$\it{{Spirometra}}$ sp. Aus1 {gid}",
                    va="center", ha="left", fontsize=7, color=col, clip_on=False)
    draw(t)
    ax.set_xlim(-0.3, D + 4.2)
    ax.set_ylim(ntip - 0.4, -0.6)
    ax.axis("off")

    # RNA-seq depth for Schistocephalus copies
    tipnodes = []
    def collect(n):
        if not n["children"]:
            tipnodes.append(n)
        for c in n["children"]:
            collect(c)
    collect(t)
    for n in tipnodes:
        sp, pid = n["name"].split("|", 1)
        if pid in RNA:
            col = SOL if sp == "S_solidus" else COT
            axr.barh(ys[id(n)], RNA[pid], height=0.6, color=col, left=1)
    axr.set_xscale("log")
    axr.set_xlim(1, 1e5)
    axr.set_xticks([1e1, 1e3, 1e5]); axr.set_xticklabels(["10", "1k", "100k"], fontsize=6.5)
    axr.set_xlabel("RNA-seq depth", fontsize=7)
    axr.tick_params(axis="y", left=False, labelleft=False)
    for s in ("top", "right", "left"):
        axr.spines[s].set_visible(False)
    axr.set_ylim(ntip - 0.4, -0.6)
    fig.savefig(a.out)
    print("->", a.out)


if __name__ == "__main__":
    main()
