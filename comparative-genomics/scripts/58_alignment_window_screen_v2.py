#!/usr/bin/env python3
"""Flag alignments in which one species is unalignable over a stretch.

For each 30-column window of the protein alignment, the three non-focal
sequences must match one another (mean pairwise identity >= 0.60) while the
focal sequence matches them poorly (mean identity < 0.25). Such a window marks
a frameshifted or mis-predicted segment rather than divergence.

Identity is computed over columns in which BOTH sequences carry a residue, and
a window must contain at least MIN_RESID residues in every sequence compared;
without these two conditions a deletion in the focal sequence is scored as
non-identity and the screen flags roughly seven times as many alignments.

Species assignment comes from the {Foreground} label in the per-species tree,
because both Schistocephalus annotations use the same g####.t1 identifiers.

Validated on the two alignments known to carry frameshifts: OG0010331
(S. solidus) and OG0007768 (S. cotti).
"""
import itertools, os, re, sys

WORK = ("/work/cyu/Schistocephalus_comparative_genomics/09_dnds"
        "/04_hyphy_B4/work")
OUT = ("/work/cyu/Schistocephalus_comparative_genomics/09_dnds"
       "/04_hyphy_B4/alignment_window_screen_v2.tsv")
WIN, MIN_OTHER, MAX_FOCAL, MIN_RESID = 30, 0.60, 0.25, 20

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}

def foreground(path):
    try:
        m = re.search(r"([A-Za-z0-9_.\-]+)\{Foreground\}", open(path).read())
        return m.group(1) if m else None
    except OSError:
        return None

def ident(a, b):
    """Identity over columns where both sequences have a residue."""
    n = sum(1 for x, y in zip(a, b) if x != "-" and y != "-")
    if n < MIN_RESID:
        return None
    return sum(1 for x, y in zip(a, b) if x == y and x != "-") / n

rows, n_og = [], 0
for d in sorted(os.listdir(WORK)):
    aln = os.path.join(WORK, d, "pep.aln")
    if not os.path.exists(aln):
        continue
    seqs = read_fasta(aln)
    if len(seqs) != 4:
        continue
    n_og += 1
    L = len(next(iter(seqs.values())))
    for sp in ("S_solidus", "S_cotti"):
        fid = foreground(os.path.join(WORK, d, "tree_%s.nwk" % sp))
        if fid is None or fid not in seqs:
            rows.append((d, sp, "NA", "NA", "no foreground label"))
            continue
        others = [s for k, s in seqs.items() if k != fid]
        focal = seqs[fid]
        hits, worst = 0, 1.0
        for i in range(0, max(1, L - WIN + 1)):
            w_f = focal[i:i + WIN]
            if WIN - w_f.count("-") < MIN_RESID:
                continue
            w_o = [o[i:i + WIN] for o in others]
            oo = [ident(w_o[0], w_o[1]), ident(w_o[0], w_o[2]), ident(w_o[1], w_o[2])]
            if any(v is None for v in oo) or sum(oo) / 3 < MIN_OTHER:
                continue
            fv = [ident(w_f, o) for o in w_o]
            if any(v is None for v in fv):
                continue
            fo = sum(fv) / 3
            if fo < MAX_FOCAL:
                hits += 1
                worst = min(worst, fo)
        rows.append((d, sp, str(hits), "%.3f" % worst if hits else "NA", "ok"))

with open(OUT, "w") as fh:
    fh.write("Orthogroup\tSpecies\tn_flagged_windows\tmin_focal_identity\tstatus\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

flagged = {}
for og, sp, h, w, st in rows:
    if st == "ok" and h != "NA" and int(h) > 0:
        flagged.setdefault(sp, []).append(og)
print("alignments screened: %d" % n_og)
for sp in ("S_solidus", "S_cotti"):
    k = len(flagged.get(sp, []))
    print("  %-12s flagged: %d (%.1f%%)" % (sp, k, 100.0 * k / max(1, n_og)))
for og, sp in (("OG0010331", "S_solidus"), ("OG0007768", "S_cotti")):
    hit = [r for r in rows if r[0] == og and r[1] == sp]
    print("  check %s %s: %s" % (og, sp, hit[0][2:4] if hit else "not in this set"))
print("written:", OUT)
