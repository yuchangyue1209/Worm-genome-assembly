#!/usr/bin/env python3
"""Screen the tier-1 loss candidates for the clustering artefact that HMGCR
turned out to be: an orthogroup with no Schistocephalus member while the
Schistocephalus proteome does contain a protein of the same gene name or KEGG
orthology, placed in a different orthogroup.

Of the 17 tier-1 orthogroups, 11 carry a gene name among their members and 10
of those have a same-named protein in both Schistocephalus proteomes under a
different orthogroup assignment. Run on the server.
"""
import collections, csv, os

BASE = "/work/cyu/Schistocephalus_comparative_genomics"
RES = (BASE + "/04_orthofinder/runs/exploratory11_scotti_filtered7_v1"
            + "/input/OrthoFinder/Results_Nov09")
V1 = BASE + "/10_gene_family_loss/v1"
ANN_DIRS = [BASE + "/05_functional_annotation/eggnog_all11_uniform_links",
            BASE + "/05_functional_annotation/eggnog_other9_uniform_v1",
            BASE + "/05_functional_annotation/eggnog"]
FOCAL = ["S_solidus", "S_cotti"]

def ann_path(sp):
    for d in ANN_DIRS:
        p = os.path.join(d, sp + ".emapper.annotations")
        if os.path.exists(p):
            return p
    return None

def read_ann(sp, keep=None):
    out, p = {}, ann_path(sp)
    if p is None:
        return out
    with open(p) as fh:
        hdr = None
        for line in fh:
            if line.startswith("#query"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip() or hdr is None:
                continue
            f = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if keep is None or f["query"] in keep:
                out[f["query"]] = f
    return out

with open(RES + "/Orthogroups/Orthogroups.tsv") as fh:
    rdr = csv.reader(fh, delimiter="\t")
    species = next(rdr)[1:]
    prot2og = {}
    for row in rdr:
        for sp, cell in zip(species, row[1:]):
            for x in cell.split(","):
                x = x.strip()
                if x:
                    prot2og[x] = row[0]
print("proteins mapped to orthogroups:", len(prot2og))

members = {}
with open(V1 + "/tier1_members.tsv") as fh:
    for row in csv.reader(fh, delimiter="\t"):
        members[row[0]] = {sp: [x.strip() for x in c.split(",") if x.strip()]
                           for sp, c in zip(species, row[1:]) if c.strip()}

wanted = collections.defaultdict(set)
for d in members.values():
    for sp, ids in d.items():
        wanted[sp].update(ids)
other_ann = {sp: read_ann(sp, wanted[sp]) for sp in wanted}
focal_ann = {sp: read_ann(sp) for sp in FOCAL}
for sp in FOCAL:
    print("%s proteome annotations: %d" % (sp, len(focal_ann[sp])))

focal_by_name, focal_by_ko = {}, {}
for sp in FOCAL:
    bn, bk = collections.defaultdict(list), collections.defaultdict(list)
    for q, f in focal_ann[sp].items():
        nm = f.get("Preferred_name", "-")
        if nm and nm != "-":
            bn[nm.upper()].append(q)
        for k in f.get("KEGG_ko", "").replace("ko:", "").split(","):
            if k and k != "-":
                bk[k].append(q)
    focal_by_name[sp], focal_by_ko[sp] = bn, bk

rows = []
for og in sorted(members):
    names, kos, n = collections.Counter(), collections.Counter(), 0
    for sp, ids in members[og].items():
        for q in ids:
            n += 1
            f = other_ann[sp].get(q)
            if not f:
                continue
            nm = f.get("Preferred_name", "-")
            if nm and nm != "-":
                names[nm.upper()] += 1
            for k in f.get("KEGG_ko", "").replace("ko:", "").split(","):
                if k and k != "-":
                    kos[k] += 1
    label = names.most_common(1)[0][0] if names else (
            kos.most_common(1)[0][0] if kos else "-")
    rec = {"Orthogroup": og, "members": n, "consensus": label}
    for sp in FOCAL:
        hits = []
        for nm, _ in names.most_common(3):
            hits += focal_by_name[sp].get(nm, [])
        for k, _ in kos.most_common(3):
            hits += focal_by_ko[sp].get(k, [])
        hits = sorted(set(hits))
        rec[sp] = ";".join("%s[%s]" % (h, prot2og.get(h, "none")) for h in hits[:4]) or "-"
        rec[sp + "_n"] = len(hits)
    rec["verdict"] = ("ARTEFACT" if (rec["S_solidus_n"] and rec["S_cotti_n"])
                      else "partial" if (rec["S_solidus_n"] or rec["S_cotti_n"])
                      else "candidate")
    rows.append(rec)

cols = ["Orthogroup", "members", "consensus", "verdict",
        "S_solidus_n", "S_solidus", "S_cotti_n", "S_cotti"]
out = V1 + "/tier1_artefact_screen.tsv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader(); w.writerows(rows)
print("\n" + "; ".join("%s %d" % (v, sum(1 for r in rows if r["verdict"] == v))
                       for v in ("ARTEFACT", "partial", "candidate")))
print("written:", out)
