#!/usr/bin/env python3
"""Summarise eggNOG annotations for the tier-1 Schistocephalus loss candidates.

Tier 1 is the subset of 51_gene_family_loss_v2.py output that is present in all
nine other cestodes and absent from both Schistocephalus annotations. For each
such orthogroup the annotations of its member proteins are pooled across the
nine species and the consensus reported, with the number of members carrying
each term. Run on the server.
"""
import collections, csv, os

BASE = "/work/cyu/Schistocephalus_comparative_genomics"
RES = (BASE + "/04_orthofinder/runs/exploratory11_scotti_filtered7_v1"
            + "/input/OrthoFinder/Results_Nov09")
V1 = BASE + "/10_gene_family_loss/v1"
ANN_DIRS = [BASE + "/05_functional_annotation/eggnog_all11_uniform_links",
            BASE + "/05_functional_annotation/eggnog_other9_uniform_v1",
            BASE + "/05_functional_annotation/eggnog"]

with open(RES + "/Orthogroups/Orthogroups.tsv") as fh:
    species = next(csv.reader(fh, delimiter="\t"))[1:]
print("species columns:", len(species))

members = {}
with open(V1 + "/tier1_members.tsv") as fh:
    for row in csv.reader(fh, delimiter="\t"):
        og, rest = row[0], row[1:]
        d = {}
        for sp, cell in zip(species, rest):
            ids = [x.strip() for x in cell.split(",") if x.strip()]
            if ids:
                d[sp] = ids
        members[og] = d
print("orthogroups read:", len(members))

wanted = collections.defaultdict(set)
for og, d in members.items():
    for sp, ids in d.items():
        wanted[sp].update(ids)

def ann_path(sp):
    for d in ANN_DIRS:
        p = os.path.join(d, sp + ".emapper.annotations")
        if os.path.exists(p):
            return p
    return None

ann = {}
for sp, ids in wanted.items():
    p = ann_path(sp)
    if p is None:
        print("  WARNING: no annotation file for", sp)
        continue
    with open(p) as fh:
        hdr = None
        for line in fh:
            if line.startswith("#query"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip() or hdr is None:
                continue
            f = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if f["query"] in ids:
                ann[(sp, f["query"])] = f
    print("  %-18s %5d members" % (sp, len(ids)))

FIELDS = ["Preferred_name", "Description", "COG_category", "KEGG_ko", "PFAMs"]

def consensus(vals, n, top=3):
    c = collections.Counter(v for v in vals if v and v not in ("-", "", "NA"))
    if not c:
        return "-"
    return "; ".join("%s (%d/%d)" % (k, v, n) for k, v in c.most_common(top))

rows = []
for og in sorted(members):
    pooled = [ann.get((sp, q)) for sp, ids in members[og].items() for q in ids]
    n = len(pooled)
    hits = [a for a in pooled if a]
    rec = {"Orthogroup": og, "members": n, "annotated": len(hits)}
    for f in FIELDS:
        rec[f] = consensus([a.get(f, "-") for a in hits], n)
    rows.append(rec)

out = V1 + "/tier1_annotation.tsv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["Orthogroup", "members", "annotated"] + FIELDS,
                       delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print("\nwritten:", out)
