#!/usr/bin/env python3
"""Audit the five prioritized species-specific orthogroups, one row per protein.

Read-only: inputs are never modified; the output directory must not exist.
For each candidate protein it reports
  * protein length and MD5, and identical sequences within the same orthogroup;
  * CDS exon count and CDS length from the species GFF3;
  * fraction of CDS bases covered by RepeatMasker intervals;
  * near-identical repeats (>=95% identity, >=500 bp) found by self-alignment
    of the locus +/- FLANK bp, split into inverted and direct copies;
  * RNA-seq support columns copied from the existing validation table.

Requires samtools and minimap2 on PATH. Run inside the
species_specific_baseline9234 directory or pass --workdir.
"""
import argparse
import csv
import hashlib
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

CANDIDATES = {
    "S_cotti": ["OG0015711"],
    "S_solidus": ["OG0016342", "OG0012892", "OG0016337", "OG0009067"],
}


def read_fasta(path):
    seqs, key = {}, None
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                key = line[1:].split()[0]
                seqs[key] = []
            elif key is not None:
                seqs[key].append(line)
    return {k: "".join(v).rstrip("*").upper() for k, v in seqs.items()}


def attributes(text):
    out = {}
    for item in text.strip().strip(";").split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def read_cds(gff, wanted):
    """Return {transcript_id: [(seqid, start, end, strand), ...]} for CDS rows."""
    cds = defaultdict(list)
    with open(gff) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            for parent in attributes(f[8]).get("Parent", "").split(","):
                pid = parent.split(":")[-1]
                if pid in wanted:
                    cds[pid].append((f[0], int(f[3]), int(f[4]), f[6]))
    return cds


def merge(intervals):
    merged = []
    for s, e in sorted(intervals):
        if merged and s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


def read_repeats(path, seqids):
    rep = defaultdict(list)
    if path is None:
        return None
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[0] in seqids:
                rep[f[0]].append((int(f[3]), int(f[4])))
    return {k: merge(v) for k, v in rep.items()}


def overlap_bp(seqid, s, e, rep):
    total = 0
    for rs, re_ in rep.get(seqid, []):
        if re_ < s:
            continue
        if rs > e:
            break
        total += min(e, re_) - max(s, rs) + 1
    return total


def self_alignment(genome, seqid, start, end, flank, tmp):
    lo, hi = max(1, start - flank), end + flank
    region = f"{seqid}:{lo}-{hi}"
    fa = Path(tmp) / "region.fa"
    with fa.open("w") as out:
        subprocess.run(["samtools", "faidx", genome, region], stdout=out, check=True)
    res = subprocess.run(["minimap2", "-X", "-c", "-x", "asm5", str(fa), str(fa)],
                         capture_output=True, text=True, check=True)
    gene_s, gene_e = start - lo, end - lo  # gene in local 0-based coordinates
    inverted, direct = [], []
    for line in res.stdout.splitlines():
        f = line.split("\t")
        qs, qe, strand, ts, te = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8])
        matches, alen = int(f[9]), int(f[10])
        if alen < 500 or matches / alen < 0.95:
            continue
        if not (qs < gene_e and qe > gene_s):  # require the query copy to overlap the gene
            continue
        label = f"{lo + ts}-{lo + te}({matches / alen:.1%},{alen}bp)"
        (inverted if strand == "-" else direct).append(label)
    return region, sorted(set(inverted)), sorted(set(direct))


def read_rna(path):
    if path is None or not Path(path).exists():
        return {}, []
    with open(path) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        return {}, []
    out = {}
    for row in rows:
        for value in row.values():
            if value:
                out.setdefault(value, row)
    return out, list(rows[0].keys())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--workdir", type=Path, default=Path("."))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--solidus-gff", required=True)
    p.add_argument("--solidus-genome", required=True)
    p.add_argument("--solidus-repeats", default=None, help="RepeatMasker .out.gff (optional)")
    p.add_argument("--cotti-gff", required=True)
    p.add_argument("--cotti-genome", required=True)
    p.add_argument("--cotti-repeats", default=None, help="RepeatMasker .out.gff (optional)")
    p.add_argument("--rna-table", default=None,
                   help="default: <workdir>/rna_repeat_validation/priority_candidate_rnaseq_support.tsv")
    p.add_argument("--flank", type=int, default=10000)
    a = p.parse_args()

    if a.out.exists():
        raise SystemExit(f"Output exists: {a.out}")
    wd = a.workdir
    paths = {
        "S_solidus": (a.solidus_gff, a.solidus_genome, a.solidus_repeats),
        "S_cotti": (a.cotti_gff, a.cotti_genome, a.cotti_repeats),
    }
    rna_path = a.rna_table or wd / "rna_repeat_validation" / "priority_candidate_rnaseq_support.tsv"
    rna, rna_fields = read_rna(rna_path)
    rna_fields = [f for f in rna_fields if f not in ("Species", "Orthogroup", "Protein_ID", "Protein")]

    members = []
    with open(wd / "focal_species_specific_orthogroups.tsv") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["Orthogroup"] in CANDIDATES.get(row["Species"], []):
                for pid in [x.strip() for x in row["Protein_IDs"].split(",") if x.strip()]:
                    members.append((row["Species"], row["Orthogroup"], pid))
    if len(members) != 15:
        print(f"WARNING: expected 15 candidate proteins, found {len(members)}")

    rows = []
    for species in CANDIDATES:
        gff, genome, rm = paths[species]
        sp_members = [m for m in members if m[0] == species]
        seqs = read_fasta(wd / f"{species}.species_specific.faa")
        cds = read_cds(gff, {m[2] for m in sp_members})
        seqids = {c[0] for v in cds.values() for c in v}
        rep = read_repeats(rm, seqids)
        md5 = {pid: hashlib.md5(seqs.get(pid, "").encode()).hexdigest() for _, _, pid in sp_members}
        by_og = defaultdict(list)
        for _, og, pid in sp_members:
            by_og[og].append(pid)
        with tempfile.TemporaryDirectory() as tmp:
            for _, og, pid in sp_members:
                parts = sorted(cds.get(pid, []), key=lambda x: x[1])
                identical = [o for o in by_og[og] if o != pid and md5[o] == md5[pid] and seqs.get(pid)]
                row = dict(Species=species, Orthogroup=og, Protein_ID=pid,
                           Length_aa=len(seqs.get(pid, "")), Identical_in_OG=",".join(identical) or "-")
                if not parts:
                    row.update(Location="CDS_not_found_in_GFF", CDS_exons="NA", CDS_bp="NA",
                               Repeat_overlap_pct="NA", Inverted_copies="NA", Direct_copies="NA")
                else:
                    seqid, strand = parts[0][0], parts[0][3]
                    start, end = min(x[1] for x in parts), max(x[2] for x in parts)
                    cds_bp = sum(x[2] - x[1] + 1 for x in parts)
                    if rep is None:
                        rpct = "not_tested"
                    else:
                        rpct = f"{100 * sum(overlap_bp(seqid, s, e, rep) for _, s, e, _ in parts) / cds_bp:.1f}"
                    _, inv, dirc = self_alignment(genome, seqid, start, end, a.flank, tmp)
                    row.update(Location=f"{seqid}:{start}-{end}({strand})", CDS_exons=len(parts),
                               CDS_bp=cds_bp, Repeat_overlap_pct=rpct,
                               Inverted_copies=";".join(inv) or "-", Direct_copies=";".join(dirc) or "-")
                support = rna.get(pid, {})
                for field in rna_fields:
                    row["RNA_" + field] = support.get(field, "NA")
                rows.append(row)

    a.out.mkdir(parents=True)
    fields = list(rows[0].keys())
    with (a.out / "candidate_protein_audit.tsv").open("w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows to {a.out / 'candidate_protein_audit.tsv'}")
    print("Self-alignment copies require >=95% identity and >=500 bp and must overlap the gene;")
    print(f"they are searched only within +/-{a.flank} bp, not genome-wide.")


if __name__ == "__main__":
    main()
