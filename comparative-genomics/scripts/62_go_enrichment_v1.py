#!/usr/bin/env python3
"""GO enrichment of fast-evolving and positively selected genes.

  pairwise  Rank eligible yn00 pairs before filtering for GO coverage.
            Use Seq1 annotations only; test all eligible background terms,
            including zero foreground counts. BH is separate per pair.

  branch    The retained two-method PSGs from 61_two_method_psg_v1.py against
            all alignments tested.

Usage: 62_go_enrichment_v1.py <dnds_dir> <eggnog_dir> -o <outdir>
                              [--psg-dir DIR] [--min-genes 5]
"""
import math, argparse, collections, csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_dnds_common import read_tsv, num, hyper_sf, bh, read_go

PAIRS = [("sol_cot", "S_solidus", "S_cotti"),
         ("spir_spro", "Spirometra_Aus1", "S_proliferum"),
         ("emul_egra", "E_multilocularis", "E_granulosus"),
         ("tsol_tmul", "T_solium", "T_multiceps")]

ap = argparse.ArgumentParser()
ap.add_argument("dnds_dir"); ap.add_argument("eggnog_dir")
ap.add_argument("-o", "--outdir", required=True)
ap.add_argument("--psg-dir")
ap.add_argument("--min-genes", type=int, default=5)
ap.add_argument("--top-frac", type=float, default=0.10)
a = ap.parse_args()
if not 0 < a.top_frac < 1 or a.min_genes < 1:
    ap.error("Require 0 < top-frac < 1 and min-genes >= 1")
if os.path.exists(a.outdir):
    sys.exit("ERROR: %s exists; refusing to overwrite." % a.outdir)
os.makedirs(a.outdir)

def go_for(sp):
    p = os.path.join(a.eggnog_dir, sp + ".emapper.annotations")
    return read_go(p, None)

GO = {}

def scan(fg, bg_go, label, fh, *, pairwise=False):
    """fg: set of gene keys; bg_go: key -> set of GO terms (foreground included)."""
    universe = [k for k, g in bg_go.items() if g]
    N = len(universe)
    fgl = [k for k in fg if bg_go.get(k)]
    n = len(fgl)
    if pairwise and not 0 < n < N:
        raise ValueError(f"{label}: insufficient GO coverage ({n}/{N})")
    if not pairwise and n < a.min_genes:
        print("  %-26s too few annotated foreground genes (%d)" % (label, n))
        return
    cnt_bg = collections.Counter(t for k in universe for t in bg_go[k])
    cnt_fg = collections.Counter(t for k in fgl for t in bg_go[k])
    terms = sorted(t for t in (cnt_bg if pairwise else cnt_fg) if cnt_bg[t] >= a.min_genes)
    if pairwise and not terms:
        raise ValueError(f"{label}: no eligible GO terms")
    ps = [hyper_sf(cnt_fg[t], N, cnt_bg[t], n) for t in terms]
    qs = bh(ps)
    recs = sorted(zip(terms, ps, qs), key=lambda x: x[1])
    for t, p, q in recs:
        fold = (cnt_fg[t] / n) / (cnt_bg[t] / N)
        fh.writerow([label, t, cnt_fg[t], n, cnt_bg[t], N,
                     "%.9g" % fold, "%.12g" % p, "%.12g" % q])
    hits = [r for r in recs if r[2] < 0.05]
    if hits:
        print("  %-26s %d term(s) at BH<0.05:" % (label, len(hits)))
        for t, p, q in hits[:6]:
            fold = (cnt_fg[t] / n) / (cnt_bg[t] / N)
            print("      %-12s %.2fx  P=%.3g  BH=%.3g" % (t, fold, p, q))
    else:
        print("  %-26s none significant (smallest BH %.3f, %d terms)"
              % (label, recs[0][2] if recs else 1.0, len(recs)))

out = open(os.path.join(a.outdir, "go_enrichment.tsv"), "w", newline="")
w = csv.writer(out, delimiter="\t")
w.writerow(["analysis", "GO", "k_foreground", "n_foreground",
            "K_background", "N_background", "fold", "P", "BH"])

print("pairwise, fastest %.0f%% by omega, each pair annotated by its own species:"
      % (100 * a.top_frac))
for tag, s1, s2 in PAIRS:
    rows = read_tsv(os.path.join(a.dnds_dir, "yn00_A_%s.tsv" % tag))
    vals = []
    for r in rows:
        if r["Status"] != "ok" or int(r["Aligned_codons"]) < 100:
            continue
        ds, omega = num(r["dS"]), num(r["omega"])
        if ds is None or not 0.01 <= ds <= 2 or omega is None or not math.isfinite(omega):
            continue
        sp, pid = r["Seq1"].split("|", 1)
        if sp != s1 or not pid or not r["Seq2"].startswith(s2 + "|"):
            raise ValueError(f"{tag}: unexpected sequence identifiers")
        vals.append((pid, omega))
    vals.sort(key=lambda x: -x[1])  # retain input order for ties
    k = max(1, round(len(vals) * a.top_frac))
    GO[s1] = go_for(s1)
    keys = {pid: GO[s1].get(pid, set()) for pid, _ in vals}
    if len(keys) != len(vals):
        raise ValueError(f"{tag}: duplicate Seq1 in one-to-one pairs")
    fgset = {pid for pid, _ in vals[:k]}
    print(f"{tag}: eligible={len(vals)}, top={k}")
    scan(fgset, keys, f"{tag} / {s1} GO", w, pairwise=True)

if a.psg_dir:
    print("branch-site, retained two-method PSGs against all tested alignments:")
    cod = read_tsv(os.path.join(a.dnds_dir, "codeml_B4_branch_site_results.tsv"))
    for sp in ("S_solidus", "S_cotti"):
        if sp not in GO:
            GO[sp] = go_for(sp)
        bg = {(sp, r["foreground_protein"]): GO[sp].get(r["foreground_protein"], set())
              for r in cod if r["Species"] == sp and r.get("foreground_protein")}
        psg = read_tsv(os.path.join(a.psg_dir, "psg_%s.tsv" % sp))
        fg = {(sp, r["protein"]) for r in psg if r["retained"] == "yes"}
        scan(fg, bg, "branch_site %s" % sp, w)
out.close()
print("\nwritten:", os.path.join(a.outdir, "go_enrichment.tsv"))
