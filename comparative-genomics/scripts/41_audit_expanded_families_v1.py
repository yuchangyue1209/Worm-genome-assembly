#!/usr/bin/env python3
"""Audit the gene families shown in Fig. 3a (expanded in Schistocephalus), one row per
S. solidus / S. cotti protein, and write per-family FASTA files for gene trees.

For every member protein of the two focal species it reports
  * length, and length relative to the median length of the family's members in the
    other nine cestodes (a copy < 70% of that median is flagged as a possible fragment);
  * location, strand and CDS exon count from the species GFF3;
  * tandem cluster: copies of the same family on the same scaffold within --cluster-gap bp;
  * fraction of CDS bases in RepeatMasker intervals (if a RepeatMasker GFF is given);
  * the most similar other copy in the same species: protein identity (BLASTP) and
    nucleotide identity of the gene loci (BLASTN), with the aligned fraction. Copies whose
    loci are >= 99% identical over >= 80% of the shorter locus are flagged: they may be
    very recent duplicates or uncollapsed haplotypes;
  * mean RNA-seq depth over the CDS (if a BAM is given);
  * Pfam domains from the species' eggNOG annotation.

Outputs (in --out, which must not exist)
  expanded_family_protein_audit.tsv   one row per protein
  expanded_family_summary.tsv         one row per family x species
  trees/<OG>.faa                      all members from the 11 species, headers species|protein

Inputs are read-only. Requires samtools, blastp and blastn on PATH.
"""
import argparse
import collections
import csv
import statistics
import subprocess
import tempfile
from pathlib import Path

ROOT = Path('/work/cyu/Schistocephalus_comparative_genomics')
OF = ROOT / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input'
RES = OF / 'OrthoFinder/Results_Nov09'
FAMILIES = ['OG0000068', 'OG0000264', 'OG0000546', 'OG0001042',   # Schistocephalus lineage
            'OG0001937',                                          # S. solidus
            'OG0000875', 'OG0000880', 'OG0000999']                # S. cotti
FOCAL = ['S_solidus', 'S_cotti']


def tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter='\t'))


def ids(cell):
    return [x.strip() for x in (cell or '').split(',') if x.strip()]


def fasta(path):
    seq, key = {}, None
    with open(path) as h:
        for line in h:
            line = line.strip()
            if line.startswith('>'):
                key = line[1:].split()[0]; seq[key] = []
            elif key:
                seq[key].append(line)
    return {k: ''.join(v).rstrip('*') for k, v in seq.items()}


def attributes(text):
    return dict(x.strip().split('=', 1) for x in text.strip().strip(';').split(';') if '=' in x)


def read_cds(gff, wanted):
    cds = collections.defaultdict(list)
    with open(gff) as h:
        for line in h:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'CDS':
                continue
            for parent in attributes(f[8]).get('Parent', '').split(','):
                pid = parent.split(':')[-1]
                if pid in wanted:
                    cds[pid].append((f[0], int(f[3]), int(f[4]), f[6]))
    return cds


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def read_repeats(path, seqids):
    if not path:
        return None
    rep = collections.defaultdict(list)
    with open(path) as h:
        for line in h:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) >= 5 and f[0] in seqids:
                rep[f[0]].append((int(f[3]), int(f[4])))
    return {k: merge(v) for k, v in rep.items()}


def overlap_bp(seqid, s, e, rep):
    return sum(max(0, min(e, re_) - max(s, rs) + 1) for rs, re_ in rep.get(seqid, []))


def read_pfam(path):
    out, hdr = {}, None
    if not path or not Path(path).exists():
        return out
    with open(path) as h:
        for line in h:
            if line.startswith('##'):
                continue
            f = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                hdr = [x.lstrip('#') for x in f]; continue
            d = dict(zip(hdr, f))
            out[d['query']] = d.get('PFAMs', '-')
    return out


def best_pairs(prog, fa, tmp):
    """All-vs-all BLAST within one FASTA; return {query: (subject, identity, aligned_fraction)}."""
    res = subprocess.run([prog, '-query', fa, '-subject', fa, '-evalue', '1e-5', '-outfmt',
                          '6 qseqid sseqid pident length qlen slen'], capture_output=True, text=True, check=True)
    agg = collections.defaultdict(lambda: [0.0, 0])  # (q, s) -> [sum pident*len, sum len]
    lens = {}
    for line in res.stdout.splitlines():
        q, s, pid, ln, ql, sl = line.split('\t')
        if q == s:
            continue
        agg[(q, s)][0] += float(pid) * int(ln); agg[(q, s)][1] += int(ln)
        lens[(q, s)] = min(int(ql), int(sl))
    best = {}
    for (q, s), (m, n) in agg.items():
        frac = min(1.0, n / lens[(q, s)])
        ident = m / n
        if q not in best or (frac * ident) > (best[q][2] * best[q][1]):
            best[q] = (s, ident, frac)
    return best


def mean_depth(bam, seqid, parts):
    if not bam:
        return 'NA'
    total, bp = 0, 0
    for _, s, e, _ in parts:
        r = subprocess.run(['samtools', 'depth', '-a', '-r', f'{seqid}:{s}-{e}', bam],
                           capture_output=True, text=True, check=True)
        for line in r.stdout.splitlines():
            total += int(line.split('\t')[2]); bp += 1
    return f'{total / bp:.1f}' if bp else '0'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--solidus-genome', default=str(ROOT / '02_standardized_data/genomes/S_solidus.fasta'))
    p.add_argument('--solidus-gff', default=str(ROOT / '02_standardized_data/gff/S_solidus.gff3'))
    p.add_argument('--solidus-repeats', default=None, help='RepeatMasker .out.gff (optional)')
    p.add_argument('--solidus-bam', default=None, help='RNA-seq BAM, indexed (optional)')
    p.add_argument('--cotti-genome', required=True)
    p.add_argument('--cotti-gff', required=True)
    p.add_argument('--cotti-repeats', default=None)
    p.add_argument('--cotti-bam', default=None)
    p.add_argument('--orthogroups', type=Path, default=RES / 'Orthogroups/Orthogroups.tsv')
    p.add_argument('--proteins', type=Path, default=OF, help='folder with <species>.faa OrthoFinder inputs')
    p.add_argument('--eggnog-dir', type=Path, default=ROOT / '05_functional_annotation/eggnog_focal_uniform_v1')
    p.add_argument('--families', nargs='+', default=FAMILIES)
    p.add_argument('--cluster-gap', type=int, default=100000)
    a = p.parse_args()
    if a.out.exists():
        raise SystemExit(f'Output exists: {a.out}')

    members = {r['Orthogroup']: r for r in tsv(a.orthogroups)}
    species = [k for k in next(iter(members.values())) if k != 'Orthogroup']
    seqs = {sp: fasta(a.proteins / f'{sp}.faa') for sp in species}
    cfg = {'S_solidus': (a.solidus_genome, a.solidus_gff, a.solidus_repeats, a.solidus_bam),
           'S_cotti': (a.cotti_genome, a.cotti_gff, a.cotti_repeats, a.cotti_bam)}

    a.out.mkdir(parents=True)
    (a.out / 'trees').mkdir()
    rows, summary = [], []
    for og in a.families:
        # per-family FASTA of all 11 species for gene trees
        with (a.out / 'trees' / f'{og}.faa').open('w') as h:
            for sp in species:
                for pid in ids(members[og].get(sp)):
                    if pid in seqs[sp]:
                        h.write(f'>{sp}|{pid}\n{seqs[sp][pid]}\n')
        other_len = [len(seqs[sp][pid]) for sp in species if sp not in FOCAL
                     for pid in ids(members[og].get(sp)) if pid in seqs[sp]]
        ref_len = statistics.median(other_len) if other_len else None

        for sp in FOCAL:
            genome, gff, rm, bam = cfg[sp]
            pids = [x for x in ids(members[og].get(sp)) if x in seqs[sp]]
            if not pids:
                summary.append(dict(Orthogroup=og, Species=sp, Copies=0))
                continue
            cds = read_cds(gff, set(pids))
            rep = read_repeats(rm, {c[0] for v in cds.values() for c in v})
            pfam = read_pfam(a.eggnog_dir / sp / f'{sp}.emapper.annotations')
            loc = {}
            for pid in pids:
                parts = sorted(cds.get(pid, []), key=lambda x: x[1])
                if parts:
                    loc[pid] = (parts[0][0], min(x[1] for x in parts), max(x[2] for x in parts), parts[0][3], parts)

            # tandem clusters
            cluster, n, prev_s, prev_end = {}, 0, None, 0
            for pid in sorted(loc, key=lambda k: (loc[k][0], loc[k][1])):
                s, st, en = loc[pid][:3]
                if s != prev_s or st - prev_end > a.cluster_gap:
                    n += 1
                    prev_end = en
                else:
                    prev_end = max(prev_end, en)
                prev_s = s
                cluster[pid] = f'C{n}'
            csize = collections.Counter(cluster.values())

            # all-vs-all similarity among copies of this species
            with tempfile.TemporaryDirectory() as tmp:
                pfa, nfa = Path(tmp) / 'p.faa', Path(tmp) / 'n.fa'
                pfa.write_text(''.join(f'>{pid}\n{seqs[sp][pid]}\n' for pid in pids))
                with nfa.open('w') as h:
                    for pid, (s, st, en, strand, _) in loc.items():
                        r = subprocess.run(['samtools', 'faidx', genome, f'{s}:{st}-{en}'],
                                           capture_output=True, text=True, check=True)
                        h.write(f'>{pid}\n' + ''.join(r.stdout.splitlines(True)[1:]))
                pbest = best_pairs('blastp', str(pfa), tmp) if len(pids) > 1 else {}
                nbest = best_pairs('blastn', str(nfa), tmp) if len(loc) > 1 else {}

            sp_rows = []
            for pid in pids:
                L = len(seqs[sp][pid])
                rel = L / ref_len if ref_len else None
                row = dict(Orthogroup=og, Species=sp, Protein_ID=pid, Length_aa=L,
                           Rel_length=f'{rel:.2f}' if rel else 'NA')
                if pid in loc:
                    s, st, en, strand, parts = loc[pid]
                    cds_bp = sum(x[2] - x[1] + 1 for x in parts)
                    rpct = 'not_tested' if rep is None else \
                        f'{100 * sum(overlap_bp(s, x[1], x[2], rep) for x in parts) / cds_bp:.1f}'
                    row.update(Location=f'{s}:{st}-{en}({strand})', CDS_exons=len(parts),
                               Cluster=f'{cluster[pid]} (n={csize[cluster[pid]]})', Repeat_CDS_pct=rpct,
                               RNA_mean_depth=mean_depth(bam, s, parts))
                else:
                    row.update(Location='CDS_not_found', CDS_exons='NA', Cluster='NA',
                               Repeat_CDS_pct='NA', RNA_mean_depth='NA')
                pb, nb = pbest.get(pid), nbest.get(pid)
                row.update(Closest_copy=pb[0] if pb else '-',
                           Protein_identity=f'{pb[1]:.1f}' if pb else '-',
                           Protein_aligned=f'{pb[2]:.2f}' if pb else '-',
                           Locus_closest=nb[0] if nb else '-',
                           Locus_identity=f'{nb[1]:.1f}' if nb else '-',
                           Locus_aligned=f'{nb[2]:.2f}' if nb else '-',
                           Pfam=pfam.get(pid, '-'))
                flags = []
                if rel is not None and rel < 0.7:
                    flags.append('possible_fragment')
                if nb and nb[1] >= 99 and nb[2] >= 0.8:
                    flags.append('near_identical_locus')
                if row['Repeat_CDS_pct'] not in ('NA', 'not_tested') and float(row['Repeat_CDS_pct']) >= 50:
                    flags.append('repeat_overlap')
                if row['RNA_mean_depth'] not in ('NA',) and float(row['RNA_mean_depth']) < 1:
                    flags.append('no_RNA')
                row['Flags'] = ','.join(flags) or '-'
                sp_rows.append(row)
            rows += sp_rows
            summary.append(dict(
                Orthogroup=og, Species=sp, Copies=len(pids),
                Reference_median_aa=ref_len if ref_len else 'NA',
                Full_length=sum('possible_fragment' not in r['Flags'] for r in sp_rows),
                Near_identical=sum('near_identical_locus' in r['Flags'] for r in sp_rows),
                Repeat=sum('repeat_overlap' in r['Flags'] for r in sp_rows),
                Scaffolds=len({loc[p][0] for p in loc}),
                Clusters=len(csize), Largest_cluster=max(csize.values()) if csize else 0,
                Copies_without_flags=sum(r['Flags'] == '-' for r in sp_rows)))

    with (a.out / 'expanded_family_protein_audit.tsv').open('x', newline='') as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)
    fields = list(max(summary, key=len))
    with (a.out / 'expanded_family_summary.tsv').open('x', newline='') as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter='\t', restval='')
        w.writeheader(); w.writerows(summary)
    print('\t'.join(fields))
    for r in summary:
        print('\t'.join(str(r.get(f, '')) for f in fields))
    print(f'\nWrote {len(rows)} proteins -> {a.out}')


if __name__ == '__main__':
    main()
