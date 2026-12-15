#!/usr/bin/env python3
"""Supplementary Fig. S3: full CRAL-TRIO homolog tree (OG0001937 plus BLASTP homologues).

Midpoint-rooted phylogram; tips coloured by lineage, OG0001937 members in bold,
UFBoot support shown as node dots, the S. solidus OG0001937 expansion bracketed.

Usage: python3 plot_figS3_CRALTRIO_full_tree.py OG0001937_homologs.treefile candidate_homologs.tsv [-o FigS3_CRALTRIO_full_tree.pdf]
"""
import argparse, csv, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

COL2 = 1.27
SOL, COT, DIPH, CYCL = "#0072B2", "#D55E00", "#333333", "#7A7A7A"
NAME = {"S_solidus": "S. solidus", "S_cotti": "S. cotti", "S_proliferum": "Sparganum proliferum",
        "Spirometra_Aus1": "Spirometra sp. Aus1", "D_latus": "D. latus", "L_intestinalis": "L. intestinalis",
        "H_microstoma": "H. microstoma", "E_multilocularis": "E. multilocularis",
        "E_granulosus": "E. granulosus", "T_solium": "T. solium", "T_multiceps": "T. multiceps"}
DIPHYLLO = {"S_proliferum", "Spirometra_Aus1", "D_latus", "L_intestinalis"}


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


def midpoint_root(root):
    """Reroot an unrooted (trifurcating) tree at the midpoint of its longest tip-to-tip path."""
    adj, sup, nodes = {}, {}, []
    def walk(n, parent):
        nodes.append(n); adj.setdefault(id(n), [])
        if parent is not None:
            adj[id(n)].append((parent, n["len"])); adj[id(parent)].append((n, n["len"]))
            sup[frozenset((id(n), id(parent)))] = n["support"]
        for c in n["children"]: walk(c, n)
    walk(root, None)
    byid = {id(n): n for n in nodes}
    def far(start):
        dist, prev, stack = {id(start): 0.0}, {id(start): None}, [start]
        while stack:
            u = stack.pop()
            for v, w in adj[id(u)]:
                if id(v) not in dist:
                    dist[id(v)] = dist[id(u)] + w; prev[id(v)] = id(u); stack.append(v)
        tipsd = {k: d for k, d in dist.items() if not byid[k]["children"]}
        k = max(tipsd, key=tipsd.get); return k, tipsd[k], prev
    a, _, _ = far(root); b, D, prev = far(byid[a])
    path = [b]
    while prev[path[-1]] is not None: path.append(prev[path[-1]])
    acc, half = 0.0, D / 2
    for u, v in zip(path, path[1:]):
        w = next(w for x, w in adj[u] if id(x) == v)
        if acc + w >= half:
            cut_u, cut_v, du = u, v, half - acc; break
        acc += w
    def build(nid, frm, blen, s):
        n = byid[nid]
        kids = [build(id(x), nid, w, sup[frozenset((id(x), nid))]) for x, w in adj[nid] if id(x) != frm]
        return {"children": kids, "name": n["name"], "len": blen, "support": s if kids else None}
    s_edge = sup[frozenset((cut_u, cut_v))]
    w = next(w for x, w in adj[cut_u] if id(x) == cut_v)
    return {"children": [build(cut_u, cut_v, du, s_edge), build(cut_v, cut_u, w - du, s_edge)],
            "name": "", "len": 0.0, "support": None}


def tips(n):
    return [n] if not n["children"] else [t for c in n["children"] for t in tips(c)]


def ladderize(n):
    for c in n["children"]: ladderize(c)
    n["children"].sort(key=lambda c: len(tips(c)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("tree", type=Path); ap.add_argument("table", type=Path)
    ap.add_argument("-o", "--out", type=Path, default=Path("FigS3_CRALTRIO_full_tree.pdf"))
    a = ap.parse_args()
    og = {}
    with a.table.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            og[f"{r['Species']}|{r['Protein_ID']}"] = r["Orthogroup"]

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})
    t = midpoint_root(parse(a.tree.read_text()))
    ladderize(t)
    all_tips = tips(t); ntip = len(all_tips)
    missing = [x["name"] for x in all_tips if x["name"] not in og]
    print("tips:", ntip, "| tips without orthogroup in table:", len(missing), missing[:5])

    xs, ys, cnt = {}, {}, [0]
    def lay(n, x):
        xs[id(n)] = x + n["len"]
        if not n["children"]:
            ys[id(n)] = cnt[0]; cnt[0] += 1
        else:
            cy = [lay(c, xs[id(n)]) for c in n["children"]]
            ys[id(n)] = (min(cy) + max(cy)) / 2
        return ys[id(n)]
    lay(t, 0.0)
    xmax = max(xs[id(x)] for x in all_tips)

    fig, ax = plt.subplots(figsize=(7.2, 0.098 * ntip + 0.6))
    def colour(sp):
        return SOL if sp == "S_solidus" else COT if sp == "S_cotti" else DIPH if sp in DIPHYLLO else CYCL
    def draw(n):
        x, y = xs[id(n)], ys[id(n)]
        if n["children"]:
            cys = [ys[id(c)] for c in n["children"]]
            ax.plot([x, x], [min(cys), max(cys)], color="black", lw=0.6, solid_capstyle="butt")
            for c in n["children"]:
                ax.plot([x, xs[id(c)]], [ys[id(c)]] * 2, color="black", lw=0.6, solid_capstyle="butt"); draw(c)
            s = n["support"]
            if s is not None and n is not t:
                if s >= 95: ax.plot(x, y, "o", ms=2.4, color="black", zorder=4)
                elif s >= 70: ax.plot(x, y, "o", ms=2.4, mfc="white", mec="black", mew=0.6, zorder=4)
        else:
            sp, pid = n["name"].split("|", 1)
            o = og.get(n["name"], "?")
            col = colour(sp)
            ax.plot([x, xmax], [y, y], color="#CCCCCC", lw=0.4, ls=(0, (1, 1.5)), zorder=1)
            sp_lab = (r"$\it{Spirometra}$ sp. Aus1" if sp == "Spirometra_Aus1"
                      else "$\\it{" + NAME[sp].replace(" ", "\\ ") + "}$")
            bold = o == "OG0001937"
            ax.text(xmax * 1.012, y, sp_lab, va="center", ha="left", fontsize=6.3, color=col, clip_on=False)
            ax.text(xmax * COL2, y, "{}  {}".format(re.sub(r"\.t\d+$", "", pid), o), va="center", ha="left",
                    fontsize=6.3, color=col, fontweight="bold" if bold else "normal", clip_on=False)
    draw(t)

    # bracket: smallest clade containing the seven S. solidus OG0001937 copies
    sol = {x["name"] for x in all_tips if x["name"].startswith("S_solidus|") and og.get(x["name"]) == "OG0001937"}
    def smallest(n):
        for c in n["children"]:
            if sol <= {x["name"] for x in tips(c)}: return smallest(c)
        return n
    cl = smallest(t); cy = [ys[id(x)] for x in tips(cl)]
    bx = xmax * 1.70
    ax.plot([bx, bx], [min(cy) - 0.3, max(cy) + 0.3], color=SOL, lw=1.2, clip_on=False)
    ax.text(bx + xmax * 0.02, (min(cy) + max(cy)) / 2, r"$\it{S.\ solidus}$" + "\nOG0001937\nexpansion",
            va="center", ha="left", fontsize=7, color=SOL, clip_on=False)
    print("bracketed clade tips:", len(cy), "support:", cl["support"])

    # scale bar
    sb = 0.5 if xmax > 2 else 0.2
    yb = ntip + 0.8
    ax.plot([0, sb], [yb, yb], color="black", lw=0.8)
    ax.text(sb / 2, yb + 0.6, f"{sb} substitutions per site", ha="center", va="top", fontsize=6.3)

    handles = [Line2D([], [], marker="o", ls="", color=c, ms=4, label=l) for c, l in
               [(SOL, "S. solidus"), (COT, "S. cotti"), (DIPH, "Other Diphyllobothriidea"), (CYCL, "Cyclophyllidea")]]
    handles += [Line2D([], [], marker="o", ls="", color="black", ms=3, label="UFBoot ≥ 95"),
                Line2D([], [], marker="o", ls="", mfc="white", mec="black", mew=0.6, ms=3, label="UFBoot 70–94")]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 0.04), frameon=False, fontsize=6.3,
              handletextpad=0.3, borderaxespad=0)
    ax.set_xlim(-xmax * 0.01, xmax * 1.02); ax.set_ylim(ntip + 1.6, -0.8); ax.axis("off")
    fig.savefig(a.out); fig.savefig(a.out.with_suffix(".png"), dpi=200)
    plt.close(fig); print("->", a.out, "xmax", round(xmax, 3))


if __name__ == "__main__":
    main()
