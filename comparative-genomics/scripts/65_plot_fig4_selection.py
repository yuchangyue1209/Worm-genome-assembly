#!/usr/bin/env python3
"""Figure 4: divergence and positive selection in Schistocephalus.

a  per-gene dN/dS for four cestode sister pairs (yn00)
b  dN against dS for the focal pair, with omega reference lines
c  codeml branch-site model A against HyPhy aBSREL, one panel per foreground
d  the genes that survive every filter, with their adjusted P values

Panels a and b reproduce 45_plot_dnds_pairwise.py; c and d are new.

Inputs
  <dnds_dir>  yn00_A_{sol_cot,spir_spro,emul_egra,tsol_tmul}.tsv,
              codeml_B4_branch_site_results.tsv, hyphy_B4_results.tsv
  --priority  priority17_secretome.tsv from the trimming review

Two conventions worth keeping in mind when editing this file. The branch-site
tables are wide: one row per orthogroup with per-species columns
FDR_PSG_<species> and absrel_FDR_<species>. And an adjusted P of exactly 0,
which aBSREL returns for the strongest cases, is a real value: it is placed at
the outer edge of the compressed band in c rather than dropped, and a hard cap
is avoided there because it would put genes that differ by orders of magnitude
on one point.
"""
import argparse, csv, math, os
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.gridspec import GridSpecFromSubplotSpec
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize

FOCAL, DIPH, CYCL, TAEN = "#C44E47", "#8B5279", "#00897B", "#B5822E"
BLUE, ORANGE, GREY, INK = "#1A6FB5", "#D4650F", "#BFC6CC", "#16323F"
MINCOD, DSLO, DSHI, WMAX = 100, 0.01, 2.0, 10
KNEE, BAND, SCALE = 10.0, 0.65, 8.0
THR = -math.log10(0.05)
ORDER = ["A_sol_cot", "A_spir_spro", "A_emul_egra", "A_tsol_tmul"]
LAB = {"A_sol_cot": ("$\\it{S.\\ solidus}$ -\n$\\it{S.\\ cotti}$", FOCAL),
       "A_spir_spro": ("$\\it{Spirometra}$ sp. Aus1 -\n$\\it{Sparganum\\ proliferum}$", DIPH),
       "A_emul_egra": ("$\\it{E.\\ multilocularis}$ -\n$\\it{E.\\ granulosus}$", CYCL),
       "A_tsol_tmul": ("$\\it{T.\\ solium}$ -\n$\\it{T.\\ multiceps}$", TAEN)}

# curated gene names and functions for panel d; the raw InterPro and
# Description fields are not used, they carry accessions and partial strings
CURATED = {
    "OG0006247": ("FGFR1OP2-like", "SIKE family"),
    "OG0006742": ("TRMT10B", "tRNA methylation"),
    "OG0003688": ("\u2013", "Uncharacterized"),
    "OG0008863": ("\u2013", "PF29732; function unresolved"),
    "OG0011164": ("\u2013", "Uncharacterized"),
    "OG0003959": ("NR4A-like", "Nuclear receptor"),
    "OG0006800": ("INSIG1", "Lipid homeostasis"),
    "OG0000326": ("NBEA/LRBA-like", "Intracellular trafficking"),
    "OG0002159": ("ECT2", "Rho GTPase regulation"),
    "OG0003904": ("DHX16", "Pre-mRNA splicing"),
    "OG0006453": ("C1D", "Nucleic acid binding"),
    "OG0001721": ("UBAC2", "Ubiquitin-associated protein"),
    "OG0009394": ("\u2013", "Uncharacterized"),
    "OG0005959": ("ANKLE2", "Nuclear envelope organization"),
    "OG0002859": ("AMMECR1-like", "Nuclear protein"),
    "OG0008880": ("\u2013", "Uncharacterized"),
    "OG0001401": ("TMEM131", "Transmembrane protein"),
}

def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None

def place(p):
    """-log10(P); above KNEE compressed into a band so order is kept."""
    if p is None:
        return None
    if p <= 0:
        return KNEE + BAND
    v = -math.log10(p)
    return v if v <= KNEE else KNEE + BAND * (1 - math.exp(-(v - KNEE) / SCALE))

def nlog(v):
    x = num(v)
    return None if x is None else (99.0 if x <= 0 else -math.log10(x))

def load_pair(path):
    out = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        try:
            for k in ("dN", "dS", "omega", "Protein_identity"):
                r[k] = float(r[k])
            r["Aligned_codons"] = int(r["Aligned_codons"])
        except ValueError:
            continue
        if (r["Status"] == "ok" and r["Aligned_codons"] >= MINCOD
                and DSLO <= r["dS"] <= DSHI and r["dN"] >= 0 and r["omega"] < WMAX):
            out.append(r)
    return out

def kde(x, grid):
    x = np.asarray(x); n = len(x)
    s = min(x.std(ddof=1), (np.percentile(x, 75) - np.percentile(x, 25)) / 1.349)
    bw = 0.9 * s * n ** -0.2
    return np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2).sum(1) \
        / (n * bw * np.sqrt(2 * np.pi))

def panel_a(ax, filt):
    grid = np.linspace(0, 1.2, 400)
    ticks, tlabs, tcols = [], [], []
    for i, k in enumerate(ORDER):
        w = np.array([r["omega"] for r in filt[k]])
        d = kde(w[w <= 1.2], grid); d = d / d.max() * 0.80
        y = len(ORDER) - 1 - i
        lab, col = LAB[k]; foc = k == "A_sol_cot"
        ax.fill_between(grid, y, y + d, color=col, alpha=0.45 if foc else 0.25,
                        lw=0, zorder=2 + i)
        ax.plot(grid, y + d, color=col, lw=1.4 if foc else 0.9, zorder=2 + i)
        med = float(np.median(w))
        ax.plot([med, med], [y, y + np.interp(med, grid, d)], color=col, lw=0.9,
                ls=(0, (2, 1.5)), zorder=9)
        ax.text(1.18, y + 0.46, "median %.2f\nn = %s" % (med, format(len(w), ",")),
                va="center", ha="right", fontsize=7, color="#6B6B6B",
                zorder=10, linespacing=1.35)
        ticks.append(y + 0.30); tlabs.append(lab); tcols.append(col)
    ax.set_xlim(0, 1.2); ax.set_ylim(-0.12, len(ORDER) - 0.05)
    ax.set_xlabel("$d_\\mathrm{N}/d_\\mathrm{S}$ per gene")
    ax.set_yticks(ticks); ax.set_yticklabels(tlabs, fontsize=7, linespacing=1.3)
    for t, c, k in zip(ax.get_yticklabels(), tcols, ORDER):
        t.set_color(c)
        if k == "A_sol_cot":
            t.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_title("Within-pair divergence")

def panel_b(ax, rows):
    dS = np.array([r["dS"] for r in rows]); dN = np.array([r["dN"] for r in rows])
    hi, nz = dN > dS, dN > 0
    ax.scatter(dS[~hi & nz], dN[~hi & nz], s=3, color="#BDBDBD", lw=0, alpha=0.5,
               zorder=2, rasterized=True)
    ax.scatter(dS[hi & nz], dN[hi & nz], s=8, color=FOCAL, lw=0, zorder=4)
    for om, ls in ((1.0, "-"), (0.5, (0, (4, 2))), (0.1, (0, (1, 2)))):
        ax.plot([0.008, 2.5], [om * 0.008, om * 2.5], color="#6B6B6B", lw=0.7,
                ls=ls, zorder=3)
        # the label sits on its own line, at the right end beyond the data,
        # with a white box that interrupts the line: no ambiguity about which
        # line it belongs to and nothing runs off the panel
        ax.text(1.95, om * 1.95, "$\\omega$ = %g" % om, fontsize=7,
                color="#6B6B6B", va="center", ha="right", zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.7))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.008, 2.5); ax.set_ylim(0.0005, 3.0)
    ax.set_xticks([0.01, 0.1, 1]); ax.set_xticklabels(["0.01", "0.1", "1"])
    ax.set_yticks([0.001, 0.01, 0.1, 1])
    ax.set_yticklabels(["0.001", "0.01", "0.1", "1"])
    ax.set_xlabel("$d_\\mathrm{S}$"); ax.set_ylabel("$d_\\mathrm{N}$")
    ax.set_title("$\\it{S.\\ solidus}$ - $\\it{S.\\ cotti}$")
    ax.text(0.03, 0.96, "%d genes\nwith $\\omega$ > 1" % int(hi.sum()),
            transform=ax.transAxes, fontsize=7, color=FOCAL, va="top",
            ha="left", linespacing=1.35)

def panel_c(axes, cod, hyp, keep):
    top = KNEE + BAND
    for ax, (sp, label, col) in zip(axes, [
            ("S_solidus", "$\\it{S.\\ solidus}$ branch", BLUE),
            ("S_cotti",   "$\\it{S.\\ cotti}$ branch",   ORANGE)]):
        k = set(keep[sp])
        pts = [(og, place(num(r.get("FDR_PSG_%s" % sp))),
                place(num(hyp.get(og, {}).get("absrel_FDR_%s" % sp))))
               for og, r in cod.items()]
        pts = [t for t in pts if t[1] is not None and t[2] is not None]
        bulk = [(x, y) for og, x, y in pts if x < THR]
        paml = [(x, y) for og, x, y in pts if x >= THR and og not in k]
        core = [(x, y) for og, x, y in pts if og in k]
        ax.axhspan(KNEE, top + 0.3, color="#F2F4F5", zorder=0)
        ax.axvspan(KNEE, top + 0.3, color="#F2F4F5", zorder=0)
        ax.axhline(THR, color="#9AA3AA", lw=0.6, ls=(0, (4, 3)), zorder=1)
        ax.axvline(THR, color="#9AA3AA", lw=0.6, ls=(0, (4, 3)), zorder=1)
        ax.scatter(*zip(*bulk), s=3, c=GREY, lw=0, alpha=0.4, zorder=2, rasterized=True)
        ax.scatter(*zip(*paml), s=9, c=col, lw=0, alpha=0.8, zorder=3)
        ax.scatter(*zip(*core), s=30, facecolors="none", edgecolors=INK, lw=0.9, zorder=4)
        ax.set_title("%s   %d retained" % (label, len(core)))
        ax.set_xlabel("codeml branch-site model A\n$-\\log_{10}$ (BH-adjusted $P$)")
        ax.set_xlim(-0.6, top + 0.3); ax.set_ylim(-0.6, top + 0.3)
        tk = [0, THR, 2.5, 5, 7.5, KNEE]
        ax.set_xticks(tk); ax.set_xticklabels(["0", "1.3", "2.5", "5", "7.5", "10"])
        ax.set_yticks(tk); ax.set_yticklabels(["0", "1.3", "2.5", "5", "7.5", "10"])
    axes[0].set_ylabel("HyPhy aBSREL\n$-\\log_{10}$ (BH-adjusted $P$)")
    plt.setp(axes[1].get_yticklabels(), visible=False)
    two = (Line2D([], [], ls="", marker="o", ms=3.6, mfc=BLUE, mec="none"),
           Line2D([], [], ls="", marker="o", ms=3.6, mfc=ORANGE, mec="none"))
    ring = Line2D([], [], ls="", marker="o", ms=5.8, mfc="none", mec=INK, mew=0.9)
    dash = Line2D([], [], ls=(0, (4, 3)), color="#9AA3AA", lw=0.7)
    axes[0].legend([two, ring, dash],
                   ["codeml BH-adjusted $P$ < 0.05",
                    "retained through all filters (panel d)",
                    "BH-adjusted $P$ = 0.05"],
                   handler_map={tuple: HandlerTuple(ndivide=None, pad=0.5)},
                   loc="upper center", bbox_to_anchor=(1.07, -0.32), ncol=3,
                   fontsize=7.5, handletextpad=0.5, columnspacing=1.5, frameon=False)

def panel_d(ax, p17, keep):
    ax.set_axis_off()
    rec = {r["OG"]: r for r in p17}
    rows = []
    for sp, col in (("S_solidus", BLUE), ("S_cotti", ORANGE)):
        for og in sorted(keep[sp], key=lambda o: float(rec[o]["Trimmed_BH"])):
            rows.append((og, col, rec[og]))
        rows.append(None)
    rows = rows[:-1]
    nr = len(rows)
    ax.set_xlim(0, 1); ax.set_ylim(nr + 3.4, -2.7)
    xc = {"bar": 0.004, "og": 0.020, "gene": 0.150, "h1": 0.272, "h2": 0.352,
          "h3": 0.432, "tm": 0.528, "fn": 0.566}
    cw, ch = 0.074, 0.84
    norm = Normalize(vmin=1.3, vmax=10.0)
    ramp = matplotlib.colormaps["Blues"]
    shade = lambda v: ramp(0.06 + 0.86 * norm(min(v, 10.0)))
    for x, t, ha in ((xc["og"], "Orthogroup", "left"), (xc["gene"], "Gene", "left"),
                     (xc["h1"] + cw / 2, "PAML", "center"),
                     (xc["h2"] + cw / 2, "Trimmed\nPAML", "center"),
                     (xc["h3"] + cw / 2, "HyPhy\naBSREL", "center"),
                     (xc["tm"], "TM", "center"),
                     (xc["fn"], "Predicted function", "left")):
        ax.text(x, -1.45, t, fontsize=7.5, fontweight="bold", ha=ha, va="center",
                color=INK, linespacing=1.25)
    for i, row in enumerate(rows):
        if row is None:
            continue
        og, col, r = row
        name, fn = CURATED[og]
        ax.add_patch(Rectangle((xc["bar"], i - 0.38), 0.009, 0.76, color=col, lw=0))
        ax.text(xc["og"], i, og, fontsize=7, va="center", color=INK)
        ax.text(xc["gene"], i, name, fontsize=7, va="center", color=INK)
        for xk, key in ((xc["h1"], "Original_BH"), (xc["h2"], "Trimmed_BH"),
                        (xc["h3"], "HyPhy_BH")):
            v = nlog(r[key])
            ax.add_patch(Rectangle((xk, i - ch / 2), cw, ch, facecolor=shade(v),
                                   edgecolor="white", lw=0.8))
            ax.text(xk + cw / 2, i, "$\\geq$10" if v >= 10 else "%.1f" % v,
                    fontsize=7, ha="center", va="center",
                    color="white" if norm(min(v, 10.0)) > 0.52 else INK)
        tm = len([t for t in (r["TM_starts"] or "").split(",") if t.strip()])
        ax.text(xc["tm"], i, str(tm), fontsize=7, ha="center", va="center", color=INK)
        ax.text(xc["fn"], i, fn, fontsize=7, va="center", color=INK)
    for sp, col, yy in (("$\\it{S.\\ solidus}$", BLUE, 3.6),
                        ("$\\it{S.\\ cotti}$", ORANGE, 13.6)):
        ax.add_patch(Rectangle((0.858, yy - 0.30), 0.015, 0.60, color=col, lw=0))
        ax.text(0.883, yy, sp, fontsize=8, va="center", color=INK)
    x0, x1, yb, hb = xc["og"], xc["og"] + 0.20, nr + 1.5, 0.55
    for j in range(80):
        f = j / 79.0
        ax.add_patch(Rectangle((x0 + (x1 - x0) * f, yb), (x1 - x0) / 79.0 + 0.0006,
                               hb, facecolor=ramp(0.06 + 0.86 * f), lw=0))
    ax.add_patch(Rectangle((x0, yb), x1 - x0, hb, facecolor="none",
                           edgecolor="#9AA3AA", lw=0.5))
    for f, t in ((0, "1.3"), ((3 - 1.3) / 8.7, "3"), ((5 - 1.3) / 8.7, "5"),
                 ((7 - 1.3) / 8.7, "7"), (1, "$\\geq$10")):
        ax.text(x0 + (x1 - x0) * f, yb + hb + 0.55, t, fontsize=7, ha="center",
                va="center", color="#6B6B6B")
    ax.text(x0, yb - 0.45, "$-\\log_{10}$ (BH-adjusted $P$)", fontsize=7,
            va="center", color=INK)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dnds_dir")
    ap.add_argument("--priority", required=True)
    ap.add_argument("-o", "--out", default="Fig4_selection.png")
    a = ap.parse_args()

    filt = {k: load_pair(os.path.join(a.dnds_dir, "yn00_%s.tsv" % k)) for k in ORDER}
    cod = {r["Orthogroup"]: r for r in csv.DictReader(
        open(os.path.join(a.dnds_dir, "codeml_B4_branch_site_results.tsv")), delimiter="\t")}
    hyp = {r["Orthogroup"]: r for r in csv.DictReader(
        open(os.path.join(a.dnds_dir, "hyphy_B4_results.tsv")), delimiter="\t")}
    p17 = list(csv.DictReader(open(a.priority), delimiter="\t"))
    keep = {sp: [r["OG"] for r in p17 if r["Species"] == sp]
            for sp in ("S_solidus", "S_cotti")}

    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "axes.titlelocation": "left",
        "xtick.direction": "out", "ytick.direction": "out",
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig = plt.figure(figsize=(7.05, 8.75))
    gs = fig.add_gridspec(3, 2, height_ratios=[2.15, 2.35, 3.95], hspace=0.44,
                          wspace=0.28, left=0.135, right=0.962, top=0.962,
                          bottom=0.016)
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])
    gsc = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, :], wspace=0.14)
    axc = [fig.add_subplot(gsc[0])]
    axc.append(fig.add_subplot(gsc[1], sharex=axc[0], sharey=axc[0]))
    axd = fig.add_subplot(gs[2, :])

    panel_a(axa, filt)
    panel_b(axb, filt["A_sol_cot"])
    panel_c(axc, cod, hyp, keep)
    panel_d(axd, p17, keep)

    # panel letters are placed in figure coordinates so that a, c and d sit on
    # one left edge whatever each axes' own margins are; b takes the left edge
    # of the right-hand column
    fig.canvas.draw()
    LX = 0.012
    for ax, L in ((axa, "a"), (axc[0], "c"), (axd, "d")):
        bb = ax.get_position()
        fig.text(LX, bb.y1 + 0.005, L, fontsize=10, fontweight="bold",
                 va="bottom", ha="left")
    bbb = axb.get_position()
    fig.text(bbb.x0 - 0.068, bbb.y1 + 0.005, "b", fontsize=10, fontweight="bold",
             va="bottom", ha="left")
    fig.savefig(a.out)
    plt.close(fig)
    print("written:", a.out)

if __name__ == "__main__":
    main()
