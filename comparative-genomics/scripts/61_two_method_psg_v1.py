#!/usr/bin/env python3
"""Positively selected genes supported by both branch-site methods.

Intersects codeml branch-site model A (48_dnds_branch_models_v1.py) with HyPhy
aBSREL (50_dnds_hyphy_absrel_v1.py) at BH < 0.05 in both, subtracts the
alignments that 58_alignment_window_screen_v2.py flagged as containing an
unalignable stretch in the focal species, and derives the lineage-specific
candidate list. Also writes the retained sets for 62_go_enrichment_v1.py.

Two things this script exists to get right:

  * A BH value of exactly 0 is the most significant result there is. Written as
    `(num(x) or 9) < 0.05`, Python evaluates `0.0 or 9` to 9 and the gene is
    dropped; 14 S. solidus and 17 S. cotti genes have aBSREL BH == 0. The
    helper `num()` returns None for a missing value and the comparison below
    tests for None explicitly.

  * Both annotations use BRAKER identifiers of the form g####.t1, so a protein
    ID is unique only within a species. Everything here is keyed by
    (species, protein); g8942.t1 is a focal protein in both species.

Usage: 61_two_method_psg_v1.py <dnds_dir> -o <outdir>
  <dnds_dir> holds codeml_B4_branch_site_results.tsv, hyphy_B4_results.tsv,
  alignment_window_screen_v2.tsv and the yn00_A_*.tsv pairwise tables.
"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_dnds_common import read_tsv, num

ap = argparse.ArgumentParser()
ap.add_argument("dnds_dir")
ap.add_argument("-o", "--outdir", required=True)
ap.add_argument("--fdr", type=float, default=0.05)
a = ap.parse_args()
if os.path.exists(a.outdir):
    sys.exit("ERROR: %s exists; refusing to overwrite." % a.outdir)
D = a.dnds_dir

cod = read_tsv(os.path.join(D, "codeml_B4_branch_site_results.tsv"))
hyp = read_tsv(os.path.join(D, "hyphy_B4_results.tsv"))
scr = read_tsv(os.path.join(D, "alignment_window_screen_v2.tsv"))
print("codeml rows %d   aBSREL rows %d   screened %d" % (len(cod), len(hyp), len(scr)))

flagged = {(r["Orthogroup"], r["Species"]) for r in scr
           if r["status"] == "ok" and r["n_flagged_windows"] not in ("NA", "")
           and int(r["n_flagged_windows"]) > 0}

def sig(rows, pcol):
    out = set()
    for r in rows:
        p = num(r.get(pcol))
        if p is not None and p < a.fdr:          # 0.0 passes; missing does not
            out.add((r["Orthogroup"], r["Species"]))
    return out

c_sig = sig(cod, "p_adj_BH")
h_sig = sig(hyp, "p_adj_BH")
os.makedirs(a.outdir)

cod_i = {(r["Orthogroup"], r["Species"]): r for r in cod}
hyp_i = {(r["Orthogroup"], r["Species"]): r for r in hyp}
n_tested = len({k[0] for k in cod_i})

summary = []
for sp in ("S_solidus", "S_cotti"):
    cs = {k for k in c_sig if k[1] == sp}
    hs = {k for k in h_sig if k[1] == sp}
    both = cs & hs
    n = len([k for k in cod_i if k[1] == sp])
    exp = len(cs) * len(hs) / n if n else 0
    fl = {k for k in both if k in flagged}
    keep = sorted(both - fl)
    n_fl_all = len([k for k in flagged if k[1] == sp])
    summary.append((sp, len(cs), len(hs), len(both), exp,
                    len(both) / exp if exp else 0, len(fl), len(keep),
                    n_fl_all, 100.0 * n_fl_all / n if n else 0))
    with open(os.path.join(a.outdir, "psg_%s.tsv" % sp), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Orthogroup", "protein", "codeml_BH", "aBSREL_BH",
                    "codeml_omega2", "alignment_flagged", "retained"])
        for k in sorted(both):
            c, h = cod_i[k], hyp_i[k]
            w.writerow([k[0], c.get("foreground_protein", ""),
                        c.get("p_adj_BH", ""), hyp_i[k].get("p_adj_BH", ""),
                        c.get("omega2", ""), "yes" if k in flagged else "no",
                        "no" if k in flagged else "yes"])

print("\n%-12s %7s %7s %6s %9s %6s %8s %9s" %
      ("", "codeml", "aBSREL", "both", "expected", "fold", "flagged", "retained"))
for sp, nc, nh, nb, exp, fold, nf, nk, nfa, pfa in summary:
    print("%-12s %7d %7d %6d %9.2f %5.0fx %8d %9d" % (sp, nc, nh, nb, exp, fold, nf, nk))
print("\nalignments screened: %d" % n_tested)
for sp, nc, nh, nb, exp, fold, nf, nk, nfa, pfa in summary:
    print("  %-12s flagged genome-wide %3d (%.2f%%)   among two-method PSGs %d/%d (%.1f%%)"
          % (sp, nfa, pfa, nf, nb, 100.0 * nf / nb if nb else 0))
shared = ({k[0] for k in c_sig & h_sig if k[1] == "S_solidus"} &
          {k[0] for k in c_sig & h_sig if k[1] == "S_cotti"})
print("\northogroups selected in both foregrounds: %d %s"
      % (len(shared), sorted(shared) if len(shared) < 10 else ""))
print("written:", a.outdir)
