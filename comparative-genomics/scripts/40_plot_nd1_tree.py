#!/usr/bin/env python3
"""Supplementary Fig. S1: ND1 maximum-likelihood tree for the sculpin-derived genome.

Panel a: whole tree rooted on the outgroup, each lineage collapsed to a triangle.
Panel b: the North American sculpin lineage expanded to unique ND1 haplotypes,
         with this study's genome highlighted and host counts for each haplotype.

Inputs (from script 39 or the manual 08_species_id run):
  --tree   IQ-TREE .treefile (support labels "SH-aLRT/UFBoot")
  --aln    trimmed alignment used for the tree (FASTA)
  --hosts  two-column TSV: GenBank accession <tab> host (Heins et al. 2024)
Only matplotlib is required (no Biopython).

Example:
  python3 40_plot_nd1_tree.py \
      --tree nd1_tree_og.treefile --aln all_nd1_og.trim.fa --hosts heins_hosts.tsv \
      --out FigS1_ND1_tree.pdf
"""
import argparse
import collections
import itertools
import re
import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

# ---------------------------------------------------------------- arguments
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--tree", required=True)
ap.add_argument("--aln", required=True)
ap.add_argument("--hosts", required=True)
ap.add_argument("--out", default="FigS1_ND1_tree.pdf", help=".pdf, .svg or .png")
ap.add_argument("--focal", default="Schistocephalus_BC_Casper", help="tip name of this study's genome")
ap.add_argument("--focal-label", default="This study (shared haplotype)")
ap.add_argument("--outgroup-prefix", default="QB314685", help="accession prefix of the outgroup tip")
ap.add_argument("--outgroup-label", default="Dibothriocephalus sp.")
ap.add_argument("--font-scale", type=float, default=1.5, help="multiply all text sizes (1 = 7-9 pt)")
ap.add_argument("--panel-case", choices=["lower", "upper"], default="lower", help="panel letters a/b or A/B")
ap.add_argument("--own-solidus", default="Ssolidus_this_study", help="tip name of this study's S. solidus genome, if included")
ap.add_argument("--support-in-b", action="store_true", help="also print node support inside panel b")
a = ap.parse_args()
FS = lambda pt: pt * a.font_scale  # noqa: E731
PL = (lambda s: s.upper()) if a.panel_case == "upper" else (lambda s: s)  # noqa: E731

hosts = {}
for line in open(a.hosts):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        hosts[f[0]] = f[1]

seqs, cur = {}, None
for line in open(a.aln):
    line = line.strip()
    if line.startswith(">"):
        cur = line[1:].split()[0]
        seqs[cur] = []
    elif cur:
        seqs[cur].append(line.upper())
seqs = {k: "".join(v) for k, v in seqs.items()}


# ---------------------------------------------------------------- Newick
def parse_newick(s):
    """Return (adjacency {u: {v: (length, label)}}, {leaf_id: name})."""
    s = s.strip().rstrip(";")
    adj = collections.defaultdict(dict)
    name = {}
    counter = itertools.count(1)
    pos = 0

    def read_node():
        nonlocal pos
        me = next(counter)
        kids = []
        if s[pos] == "(":
            pos += 1
            while True:
                kids.append(read_child())
                if s[pos] == ",":
                    pos += 1
                    continue
                pos += 1  # ')'
                break
        label = re.match(r"[^,():;]*", s[pos:]).group(0)
        pos += len(label)
        for c, clab, cl in kids:
            adj[me][c] = adj[c][me] = (cl, clab)
        if not kids:
            name[me] = label
        return me, label

    def read_child():
        nonlocal pos
        me, label = read_node()
        length = 0.0
        if pos < len(s) and s[pos] == ":":
            m = re.match(r":([0-9.eE+-]+)", s[pos:])
            length = float(m.group(1))
            pos += len(m.group(0))
        return me, label, length

    read_node()
    return adj, name


adj, name = parse_newick(open(a.tree).read())
leaf = {v: k for k, v in name.items()}
missing = set(seqs) ^ set(leaf)
if missing:
    sys.exit(f"ERROR: tree and alignment tip names differ: {sorted(missing)[:5]}")


def group(n):
    """Lineage of each tip (ND1 clades as recovered in this tree)."""
    if n == a.focal:
        return "NA"
    if n.startswith(a.outgroup_prefix):
        return "og"
    if n.startswith("KT32691"):
        return "cotti"
    if n.startswith("MW602516") or n.startswith("OR902594"):
        return "pun"
    if n.startswith("OR"):
        x = int(n[2:8])
        if x <= 902573:
            return "NA"
    return "sol"  # S. solidus mitogenomes, threespine- and other ninespine-host worms


# root at the node where the outgroup attaches
og_leaf = [leaf[n] for n in leaf if group(n) == "og"]
if len(og_leaf) != 1:
    sys.exit("ERROR: expected exactly one outgroup tip")
og_leaf = og_leaf[0]
root = next(iter(adj[og_leaf]))
children, parent = collections.defaultdict(list), {}
stack = [(root, None)]
while stack:
    u, p = stack.pop()
    for v in adj[u]:
        if v != p:
            children[u].append(v)
            parent[v] = u
            stack.append((v, u))
blen = {v: adj[v][parent[v]][0] for v in parent}
support = {v: adj[v][parent[v]][1] for v in parent if v not in name}


def tips(u):
    return [name[u]] if u in name else [t for c in children[u] for t in tips(c)]


def depth(u):
    d = 0.0
    while u in parent:
        d += blen[u]
        u = parent[u]
    return d


def mrca(names):
    paths = []
    for n in names:
        u, path = leaf[n], [leaf[n]]
        while u in parent:
            u = parent[u]
            path.append(u)
        paths.append(path[::-1])
    m = None
    for col in zip(*paths):
        if len(set(col)) != 1:
            break
        m = col[0]
    return m


groups = collections.defaultdict(list)
for n in leaf:
    groups[group(n)].append(n)
node = {}
for g in ("NA", "cotti", "sol", "pun"):
    node[g] = mrca(groups[g])
    if sorted(tips(node[g])) != sorted(groups[g]):
        sys.exit(f"ERROR: lineage {g} is not monophyletic in this tree; check group()")
sculpin = mrca(groups["NA"] + groups["cotti"])
stick = mrca(groups["sol"] + groups["pun"])


def pdist(x, y):
    sites = [(i, j) for i, j in zip(x, y) if i in "ACGT" and j in "ACGT"]
    return sum(i != j for i, j in sites) / len(sites)


print("Group mean ND1 p-distance (focal vs):")
for g in ("NA", "cotti", "sol", "pun", "og"):
    v = [pdist(seqs[a.focal], seqs[t]) for t in groups[g] if t != a.focal]
    print(f"  {g:6s} n={len(v):3d} mean={statistics.mean(v):.3f} min={min(v):.3f} max={max(v):.3f}")
v = [pdist(seqs[x], seqs[y]) for x in groups["sol"] for y in groups["pun"]]
print(f"  S. solidus vs S. pungitii mean={statistics.mean(v):.3f}")
if a.own_solidus in seqs:
    for g in ("sol", "pun", "NA", "cotti"):
        v = [pdist(seqs[a.own_solidus], seqs[t]) for t in groups[g] if t != a.own_solidus]
        print(f"  own S. solidus vs {g:6s} mean={statistics.mean(v):.3f} min={min(v):.3f}")


def fmt_support(u):
    lab = support.get(u, "")
    if "/" not in lab:
        return None
    sh, uf = lab.split("/")[:2]
    return f"{float(sh):.0f}/{float(uf):.0f}"


def it(text):
    return r"$\it{" + text.replace(" ", r"\,") + "}$"


# ---------------------------------------------------------------- figure
plt.rcParams.update({"font.size": FS(8), "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                     "savefig.dpi": 400, "savefig.bbox": "tight"})
C = {"NA": "#D55E00", "cotti": "#595959", "sol": "#7F7F7F", "pun": "#A6A6A6", "line": "0.2"}
# hosts in panel b: filled vs open black circles, so they are not confused with the lineage colours of panel a
HOST_STYLE = {"Cottus aleuticus": dict(color="black", edgecolor="black"),
              "Cottus cognatus": dict(facecolor="white", edgecolor="black", linewidth=0.9)}

fig, (axa, axb) = plt.subplots(2, 1, figsize=(7.2, 8.2 * min(a.font_scale, 1.25)), gridspec_kw={"height_ratios": [3.0, 5.2], "hspace": 0.12})

# ---- panel a: collapsed lineages
H = {"NA": 2.2, "cotti": 0.9, "sol": 1.6, "pun": 0.9, "og": 0.4}
ypos, ycur = {}, 0.0
for k in ("NA", "cotti", "sol", "pun", "og"):
    ypos[k] = (ycur, ycur + H[k])
    ycur += H[k] + 0.45 * a.font_scale
mid = {k: sum(v) / 2 for k, v in ypos.items()}
ny = {node[k]: mid[k] for k in ("NA", "cotti", "sol", "pun")}
ny[og_leaf] = mid["og"]
ny[sculpin] = (mid["NA"] + mid["cotti"]) / 2
ny[stick] = (mid["sol"] + mid["pun"]) / 2
ny[root] = (ny[sculpin] + ny[stick] + ny[og_leaf]) / 3


def draw_edge(ax, u, ymap, xmap):
    p = parent_map[u]
    ax.plot([xmap[p], xmap[p]], [ymap[p], ymap[u]], color=C["line"], lw=1, solid_capstyle="butt")
    ax.plot([xmap[p], xmap[u]], [ymap[u], ymap[u]], color=C["line"], lw=1, solid_capstyle="butt")


parent_map = parent
xa = {u: depth(u) for u in list(ny)}
for u in (sculpin, stick, og_leaf, node["NA"], node["cotti"], node["sol"], node["pun"]):
    draw_edge(axa, u, ny, xa)
labels = {
    "NA": ("North American sculpin lineage", False,
           f"Alaska ({it('C. aleuticus')}, {it('C. cognatus')}; n = {len(groups['NA']) - 1}) + this study ({it('S. cotti')})"),
    "cotti": ("S. cotti", True, f"{it('C. gobio')}, Europe (n = {len(groups['cotti'])})"),
    "sol": ("S. solidus", True, ("this study + " if a.own_solidus in seqs else "")
            + f"reference mitogenomes + stickleback-host worms (n = {len(groups['sol'])})"),
    "pun": ("S. pungitii", True, f"reference mitogenome + ninespine-host worm (n = {len(groups['pun'])})"),
}
for k, (title, italic, sub) in labels.items():
    u = node[k]
    x0 = xa[u]
    d = max(max(depth(leaf[t]) for t in tips(u)) - x0, 0.004)
    y0, y1 = ypos[k]
    axa.add_patch(Polygon([[x0, mid[k]], [x0 + d, y0 + 0.08], [x0 + d, y1 - 0.08]], closed=True,
                          fc=C[k], ec=C[k], lw=0.8, alpha=0.85 if k == "NA" else 0.6))
    axa.text(x0 + d + 0.008, mid[k] - 0.05, title, va="bottom", ha="left", fontsize=FS(9),
             style="italic" if italic else "normal", fontweight="normal" if italic else "bold")
    axa.text(x0 + d + 0.008, mid[k] + 0.05, sub, va="top", ha="left", fontsize=FS(8), color="0.25")
axa.text(xa[og_leaf] + 0.008, mid["og"], it(a.outgroup_label.split()[0]) + " " + " ".join(a.outgroup_label.split()[1:])
         + " (outgroup)", va="center", ha="left", fontsize=FS(8), color="0.25")
for u in (sculpin, stick, node["NA"], node["sol"], node["pun"]):
    s = fmt_support(u)
    if s:
        axa.text(xa[u] - 0.005, ny[u] - 0.05, s, ha="right", va="bottom", fontsize=FS(7), color="0.25")
sy = ypos["og"][1] + 0.35
axa.plot([0, 0.05], [sy, sy], color="black", lw=1)
axa.annotate("0.05 substitutions/site", (0.05, sy), xytext=(4, 0), textcoords="offset points", ha="left", va="center", fontsize=FS(7))
axa.set_ylim(sy + 0.4, -0.35)
axa.set_xlim(-0.01, 0.82)
axa.axis("off")
axa.text(-0.02, 1.0, PL("a"), transform=axa.transAxes, fontsize=FS(10), fontweight="bold", va="bottom")

# ---- panel b: North American sculpin lineage, unique haplotypes
na_tips = tips(node["NA"])
hap = collections.defaultdict(list)
for t in na_tips:
    hap[seqs[t]].append(t)
rep = {}
for members in hap.values():
    r = a.focal if a.focal in members else sorted(members)[0]
    rep[r] = members
print(f"North American sculpin lineage: {len(na_tips)} sequences, {len(rep)} haplotypes")
print("Focal haplotype shared with:", sorted(m for m in rep[a.focal] if m != a.focal))

# prune the subtree to one tip per haplotype and remove unary nodes
keep = {leaf[r] for r in rep}
sub_children, sub_len = {}, {}


def build2(u):
    if u in name:
        return (u, blen[u]) if u in keep else None
    kids = [k for k in (build2(c) for c in children[u]) if k is not None]
    if not kids:
        return None
    if len(kids) == 1:
        k, l = kids[0]
        return (k, l + blen.get(u, 0.0))
    sub_children[u] = [k for k, _ in kids]
    for k, l in kids:
        sub_len[k] = l
    return (u, blen.get(u, 0.0))


sub_root, _ = build2(node["NA"])
x_b = {sub_root: 0.0}


def set_x(u):
    for k in sub_children.get(u, []):
        x_b[k] = x_b[u] + sub_len[k]
        set_x(k)


set_x(sub_root)
order = []


def dfs(u):
    if u not in sub_children:
        order.append(u)
        return
    for k in sorted(sub_children[u], key=lambda c: (len(tips(c)) if c not in name else 1)):
        dfs(k)


dfs(sub_root)
y_b = {u: i for i, u in enumerate(order)}


def set_y(u):
    if u in sub_children:
        ys = [set_y(k) for k in sub_children[u]]
        y_b[u] = (min(ys) + max(ys)) / 2
    return y_b[u]


set_y(sub_root)
for u, ks in sub_children.items():
    ys = [y_b[k] for k in ks]
    axb.plot([x_b[u], x_b[u]], [min(ys), max(ys)], color=C["line"], lw=1)
    for k in ks:
        axb.plot([x_b[u], x_b[k]], [y_b[k], y_b[k]], color=C["line"], lw=1)
    s = fmt_support(u) if a.support_in_b else None
    if s and u != sub_root:
        sh, uf = map(float, s.split("/"))
        if sh >= 80 and uf >= 95:
            axb.text(x_b[u] + 0.00012, y_b[u], s, ha="left", va="center", fontsize=FS(7), color="0.25",
                     bbox=dict(fc="white", ec="none", pad=0.3))
xmax = max(x_b.values())
lab_x = xmax + 0.0015
COLW = 0.0062 * a.font_scale  # spacing between host columns
for u in order:
    members = rep[name[u]]
    counts = collections.Counter(hosts.get(m, "") for m in members if m != a.focal)
    is_focal = a.focal in members
    x = x_b[u]
    axb.plot([x, lab_x - 0.0003], [y_b[u], y_b[u]], color="0.8", lw=0.6, ls=":", zorder=0)
    # host-count markers
    xx = lab_x
    for h in ("Cottus aleuticus", "Cottus cognatus"):
        if counts.get(h):
            axb.scatter([xx], [y_b[u]], s=(14 + 10 * counts[h]) * a.font_scale, zorder=3, **HOST_STYLE[h])
            axb.text(xx + 0.0008 * a.font_scale, y_b[u], str(counts[h]), va="center", ha="left", fontsize=FS(7), color="0.25")
        xx += COLW
    if is_focal:
        axb.scatter([x], [y_b[u]], marker="*", s=110, color=C["NA"], edgecolor="black", linewidth=0.5, zorder=4)
        axb.text(xx + 0.0004, y_b[u], a.focal_label.replace("C. asper", it("C. asper")),
                 va="center", ha="left", fontsize=FS(8), fontweight="bold", color=C["NA"])
# header and legend for host columns
hdr_y = -0.9
axb.annotate(it("C. aleuticus"), (lab_x, hdr_y), xytext=(0, 0), textcoords="offset points", ha="center", va="bottom", fontsize=FS(7), color="0.25")
axb.annotate(it("C. cognatus"), (lab_x + COLW, hdr_y), xytext=(0, 0), textcoords="offset points", ha="center", va="bottom", fontsize=FS(7), color="0.25")
axb.annotate("Alaskan worms per haplotype", (lab_x + COLW / 2, hdr_y), xytext=(0, FS(7) * 1.9), textcoords="offset points", ha="center", va="bottom", fontsize=FS(7), color="0.25")
bar_y = len(order) + 0.6
axb.plot([0, 0.0025], [bar_y, bar_y], color="black", lw=1)
axb.annotate("0.0025 substitutions/site", (0.0025, bar_y), xytext=(4, 0), textcoords="offset points", ha="left", va="center", fontsize=FS(7))
axb.set_ylim(bar_y + 1.0, -3.2)
axb.set_xlim(-0.0005, lab_x + 0.017 * a.font_scale)
axb.axis("off")
axb.text(-0.02, 1.0, PL("b"), transform=axb.transAxes, fontsize=FS(10), fontweight="bold", va="bottom")

fig.savefig(a.out)
print("Wrote", a.out)
