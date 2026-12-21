#!/usr/bin/env python3
"""Per-family repeat content in the two Schistocephalus assemblies.

Both genomes are masked with the same combined library, so family names are
comparable. For each consensus the bases it occupies are counted after merging
overlapping hits of that same family, which a plain sum of hit lengths would
double-count. Consensus names carry the library they came from as an Ssol_ or
Scot_ prefix.

The output shows why family-level attribution is not reported in the
manuscript: the largest per-family differences come in pairs of opposite sign
within the same class, because the combined library still holds one consensus
per species for many elements and each hit goes to whichever scores best. The
five largest LINE/RTE-BovB families differ individually by up to 28 Mb but sum
to -1.75 Mb between the two species.

Usage: 57_repeat_family_summary_v1.py <Ssol.out> <Scot.out> -o <outdir>
"""
import argparse, collections, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("sol_out"); ap.add_argument("cot_out")
ap.add_argument("-o", "--outdir", required=True)
a = ap.parse_args()
if os.path.exists(a.outdir):
    sys.exit("ERROR: %s exists; refusing to overwrite." % a.outdir)

def load(path):
    iv = collections.defaultdict(lambda: collections.defaultdict(list))
    cls, n = {}, 0
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            seq, beg, end, fam, cl = f[4], int(f[5]), int(f[6]), f[9], f[10]
            iv[fam][seq].append((beg, end))
            cls.setdefault(fam, cl)
            n += 1
    print("  %s: %d hits, %d families" % (os.path.basename(path), n, len(iv)), flush=True)
    return iv, cls

def occupied(seqmap):
    tot = 0
    for spans in seqmap.values():
        spans.sort()
        cs, ce = spans[0]
        for s, e in spans[1:]:
            if s <= ce + 1:
                if e > ce:
                    ce = e
            else:
                tot += ce - cs + 1
                cs, ce = s, e
        tot += ce - cs + 1
    return tot

print("reading:", flush=True)
sol_iv, sol_cls = load(a.sol_out)
cot_iv, cot_cls = load(a.cot_out)
os.makedirs(a.outdir)

fams = sorted(set(sol_iv) | set(cot_iv))
cls = dict(cot_cls); cls.update(sol_cls)
rows = []
for fam in fams:
    s = occupied(sol_iv[fam]) if fam in sol_iv else 0
    c = occupied(cot_iv[fam]) if fam in cot_iv else 0
    rows.append((fam, cls.get(fam, "Unknown"),
                 "Ssol" if fam.startswith("Ssol_") else "Scot", s, c, c - s))

fam_path = os.path.join(a.outdir, "repeat_family_bp.tsv")
with open(fam_path, "w") as fh:
    fh.write("family\tclass\tlibrary_of_origin\tS_solidus_bp\tS_cotti_bp\tdifference_bp\n")
    for r in sorted(rows, key=lambda x: -abs(x[5])):
        fh.write("%s\t%s\t%s\t%d\t%d\t%d\n" % r)

bycls = collections.defaultdict(lambda: [0, 0])
for fam, cl, lib, s, c, d in rows:
    bycls[cl][0] += s
    bycls[cl][1] += c
cls_path = os.path.join(a.outdir, "repeat_class_bp.tsv")
with open(cls_path, "w") as fh:
    fh.write("class\tS_solidus_bp\tS_cotti_bp\tdifference_bp\n")
    for cl, (s, c) in sorted(bycls.items(), key=lambda kv: -abs(kv[1][1] - kv[1][0])):
        fh.write("%s\t%d\t%d\t%d\n" % (cl, s, c, c - s))

ts = sum(r[3] for r in rows); tc = sum(r[4] for r in rows)
print("\nsummed over families (within-family overlaps merged, between-family not):")
print("  S. solidus %.1f Mb   S. cotti %.1f Mb   difference %+.1f Mb"
      % (ts / 1e6, tc / 1e6, (tc - ts) / 1e6))
print("\ntop 25 families by absolute difference:")
print("%-30s %-20s %4s %9s %9s %9s" % ("family", "class", "lib", "Ssol_Mb", "Scot_Mb", "diff_Mb"))
for fam, cl, lib, s, c, d in sorted(rows, key=lambda x: -abs(x[5]))[:25]:
    print("%-30s %-20s %4s %9.2f %9.2f %+9.2f"
          % (fam[:30], cl[:20], lib, s / 1e6, c / 1e6, d / 1e6))
print("\nby class, top 12:")
print("%-24s %9s %9s %9s" % ("class", "Ssol_Mb", "Scot_Mb", "diff_Mb"))
for cl, (s, c) in sorted(bycls.items(), key=lambda kv: -abs(kv[1][1] - kv[1][0]))[:12]:
    print("%-24s %9.2f %9.2f %+9.2f" % (cl[:24], s / 1e6, c / 1e6, (c - s) / 1e6))
print("\nwritten: %s\n         %s" % (fam_path, cls_path))
