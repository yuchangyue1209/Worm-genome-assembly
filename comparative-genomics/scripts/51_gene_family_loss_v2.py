#!/usr/bin/env python3
"""Schistocephalus gene-family losses from the OrthoFinder gene-count matrix.

Ancestral presence is inferred phylogenetically, not by counting species: a
family seen in at least one other diphyllobothriidean AND at least one
cyclophyllidean was present in the common ancestor of the two orders, hence in
the ancestor of Schistocephalus. The strict criterion requires two of each,
which tolerates one spurious ortholog or one annotation error per group.

Outputs genus-level losses (0 copies in both Schistocephalus) and
species-level losses (0 in one). Candidates only: absence from an annotation
is not absence from a genome. Run on the server against
04_orthofinder/.../Orthogroups/Orthogroups.GeneCount.tsv.
"""
import argparse, csv, os, sys

SOL, COT = "S_solidus", "S_cotti"
DIPH = ["D_latus", "L_intestinalis", "S_proliferum", "Spirometra_Aus1"]
CYCL = ["E_granulosus", "E_multilocularis", "H_microstoma", "T_multiceps", "T_solium"]

ap = argparse.ArgumentParser()
ap.add_argument("counts", help="Orthogroups.GeneCount.tsv")
ap.add_argument("-o", "--outdir", required=True, help="output directory (must not exist)")
a = ap.parse_args()
if os.path.exists(a.outdir):
    sys.exit("ERROR: %s exists; refusing to overwrite." % a.outdir)

with open(a.counts) as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
cols = set(rows[0])
missing = [c for c in [SOL, COT] + DIPH + CYCL if c not in cols]
if missing:
    sys.exit("ERROR: columns not found: %s" % ", ".join(missing))

print("S. solidus / S. cotti : %s / %s" % (SOL, COT))
print("other Diphyllobothriidea (%d): %s" % (len(DIPH), ", ".join(DIPH)))
print("Cyclophyllidea (%d): %s" % (len(CYCL), ", ".join(CYCL)))
os.makedirs(a.outdir)

others = DIPH + CYCL
cat = {"both": [], "sol_only": [], "cot_only": []}
n_strict = {"both": 0, "sol_only": 0, "cot_only": 0}

for r in rows:
    s, c = int(r[SOL]), int(r[COT])
    if s and c:
        continue
    nd = sum(1 for o in DIPH if int(r[o]) > 0)
    nc = sum(1 for o in CYCL if int(r[o]) > 0)
    if nd < 1 or nc < 1:
        continue
    strict = "yes" if (nd >= 2 and nc >= 2) else "no"
    tot = sum(int(r[o]) for o in others)
    mx = max(int(r[o]) for o in others)
    key = "both" if (s == 0 and c == 0) else ("sol_only" if s == 0 else "cot_only")
    cat[key].append((r["Orthogroup"], s, c, nd, nc, strict, tot, mx,
                     ";".join("%s:%s" % (o, r[o]) for o in others if int(r[o]) > 0)))
    if strict == "yes":
        n_strict[key] += 1

hdr = ["Orthogroup", "S_solidus", "S_cotti", "n_other_Diphyllobothriidea_of_4",
       "n_Cyclophyllidea_of_5", "passes_strict", "total_copies_in_others",
       "max_copies_in_one_other", "copies_in_others"]
for key, label in [("both", "lost_in_both"),
                   ("sol_only", "lost_in_S_solidus_only"),
                   ("cot_only", "lost_in_S_cotti_only")]:
    recs = sorted(cat[key], key=lambda x: (-(x[3] + x[4]), -x[6]))
    path = os.path.join(a.outdir, label + ".tsv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(hdr)
        w.writerows(recs)
    print("%-24s lenient %5d   strict %5d   -> %s"
          % (label, len(recs), n_strict[key], path))

print("\nlenient: >=1 other Diphyllobothriidea and >=1 Cyclophyllidea")
print("strict : >=2 of each")
