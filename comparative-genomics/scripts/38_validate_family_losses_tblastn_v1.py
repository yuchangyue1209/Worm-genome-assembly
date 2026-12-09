#!/usr/bin/env python3
"""Genome-based validation of CAFE families that have no annotated member in
S. solidus and/or S. cotti.

Families tested
  ancestor : contracted on the Schistocephalus ancestral branch with no member in
             either focal proteome (searched in both genomes)
  S_solidus / S_cotti : contracted on that terminal branch with no member in that
             species (searched in that genome only)

For each family one query protein (the longest member) is taken from the closest
species that has a member (order in --query-order). TBLASTN hits are grouped into
loci (same scaffold, HSPs within --locus-gap bp); the locus covering most of the
query is reported with its mean identity and any annotated gene it overlaps, and
the orthogroup (or 'unassigned') of that gene.

Classification per family and genome
  present_unannotated     locus coverage >= --present-cov and identity >= --min-id,
                          no annotated gene at the locus
  present_other_OG        as above, locus overlaps an annotated gene assigned to
                          another orthogroup (or unassigned)
  possible_paralog        as present_other_OG, but that orthogroup also contains a
                          member of the query species (the hit may be a paralog)
  partial                 coverage >= --partial-cov but below --present-cov
  not_detected            otherwise
Inputs are read-only; existing hit tables in --out are reused, so the script can
be rerun after an interruption. Requires makeblastdb and tblastn on PATH.
"""
import argparse
import collections
import csv
import subprocess
from pathlib import Path

ROOT = Path('/work/cyu/Schistocephalus_comparative_genomics')
OF = ROOT / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input'
RES = OF / 'OrthoFinder/Results_Nov09'
QUERY_ORDER = ['Spirometra_Aus1', 'D_latus', 'S_proliferum', 'L_intestinalis', 'H_microstoma',
               'E_multilocularis', 'E_granulosus', 'T_solium', 'T_multiceps', 'S_cotti', 'S_solidus']


def tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def ids(cell):
    return [x.strip() for x in (cell or '').split(',') if x.strip()]


def fasta(path):
    seq, key = {}, None
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith('>'):
                key = line[1:].split()[0]; seq[key] = []
            elif key:
                seq[key].append(line)
    return {k: ''.join(v).rstrip('*') for k, v in seq.items()}


def genes_from_gff(path):
    genes = collections.defaultdict(list)
    with open(path) as handle:
        for line in handle:
            f = line.rstrip('\n').split('\t')
            if len(f) > 8 and f[2] == 'gene':
                attr = dict(x.split('=', 1) for x in f[8].strip(';').split(';') if '=' in x)
                genes[f[0]].append((int(f[3]), int(f[4]), attr.get('ID', '').split(':')[-1]))
    return genes


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--cafe-change', type=Path, required=True, help='CAFE Gamma_change.tab')
    p.add_argument('--ancestor-table', type=Path, required=True,
                   help='ancestral_branch_family_summary.tsv (Orthogroup, Direction, Focal_extant_proteins)')
    p.add_argument('--solidus-genome', required=True)
    p.add_argument('--solidus-gff', required=True)
    p.add_argument('--cotti-genome', required=True)
    p.add_argument('--cotti-gff', required=True)
    p.add_argument('--orthogroups', type=Path, default=RES / 'Orthogroups/Orthogroups.tsv')
    p.add_argument('--proteins', type=Path, default=OF, help='folder with <species>.faa OrthoFinder inputs')
    p.add_argument('--query-order', nargs='+', default=QUERY_ORDER)
    p.add_argument('--evalue', default='1e-5')
    p.add_argument('--threads', type=int, default=16)
    p.add_argument('--locus-gap', type=int, default=200000)
    p.add_argument('--present-cov', type=float, default=70)
    p.add_argument('--partial-cov', type=float, default=30)
    p.add_argument('--min-id', type=float, default=50)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    summary_path = a.out / 'family_loss_validation.tsv'
    if summary_path.exists():
        raise SystemExit(f'{summary_path} exists; use a new --out')

    # ---- families to test --------------------------------------------------
    members = {r['Orthogroup']: r for r in tsv(a.orthogroups)}
    species = [k for k in next(iter(members.values())) if k != 'Orthogroup']
    with open(a.cafe_change) as handle:
        reader = csv.reader(handle, delimiter='\t')
        header = [h.strip().lstrip('#') for h in next(reader)]
        change = {r[0]: dict(zip(header, r)) for r in reader if r}
    col = {sp: [h for h in header if h.startswith(sp + '<')] for sp in ('S_solidus', 'S_cotti')}
    tests = []  # (group, OG, genomes to search)
    for r in tsv(a.ancestor_table):
        if r['Direction'] == 'Contraction' and int(r.get('Focal_extant_proteins', 1)) == 0:
            tests.append(('ancestor', r['Orthogroup'], ['S_solidus', 'S_cotti']))
    for sp in ('S_solidus', 'S_cotti'):
        if len(col[sp]) != 1:
            raise SystemExit(f'Cannot find CAFE column for {sp}')
        for og, r in change.items():
            if og in members and int(r[col[sp][0]]) < 0 and not ids(members[og][sp]):
                tests.append((sp, og, [sp]))
    print({g: sum(t[0] == g for t in tests) for g in ('ancestor', 'S_solidus', 'S_cotti')}, flush=True)

    # ---- query proteins -----------------------------------------------------
    seqs = {sp: fasta(a.proteins / f'{sp}.faa') for sp in species}
    # ancestral families: closest outgroup first; terminal losses: the sister species first
    first = {'ancestor': [], 'S_solidus': ['S_cotti'], 'S_cotti': ['S_solidus']}
    queries = {}
    for group, og, _ in tests:
        for sp in first[group] + [x for x in a.query_order if x not in first[group]]:
            m = [i for i in ids(members[og].get(sp)) if i in seqs.get(sp, {})]
            if m:
                best = max(m, key=lambda i: len(seqs[sp][i]))
                queries[f'{og}|{group}'] = (sp, best, seqs[sp][best])
                break
    # write one query file per genome
    genomes = {'S_solidus': (a.solidus_genome, a.solidus_gff), 'S_cotti': (a.cotti_genome, a.cotti_gff)}
    need = collections.defaultdict(set)
    for group, og, targets in tests:
        for t in targets:
            if f'{og}|{group}' in queries:
                need[t].add(f'{og}|{group}')

    hits = {}
    for g, (genome, _) in genomes.items():
        qfa = a.out / f'{g}.queries.faa'
        qfa.write_text(''.join(f'>{og}\n{queries[og][2]}\n' for og in sorted(need[g])))
        out = a.out / f'{g}.tblastn.tsv'
        if not out.exists() or out.stat().st_size == 0:
            db = a.out / f'{g}_db'
            if not Path(str(db) + '.nsq').exists() and not Path(str(db) + '.00.nsq').exists():
                subprocess.run(['makeblastdb', '-in', genome, '-dbtype', 'nucl', '-out', str(db)],
                               check=True, stdout=subprocess.DEVNULL)
            print(f'TBLASTN {len(need[g])} queries against {g} ...', flush=True)
            tmp = out.with_suffix('.partial')
            subprocess.run(['tblastn', '-query', str(qfa), '-db', str(db), '-evalue', a.evalue,
                            '-num_threads', str(a.threads), '-max_target_seqs', '10', '-outfmt',
                            '6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore',
                            '-out', str(tmp)], check=True)
            tmp.rename(out)
        h = collections.defaultdict(list)
        for line in open(out):
            q, s, pid, ln, ql, qs, qe, ss, se, ev, bs = line.rstrip('\n').split('\t')
            h[q].append((s, min(int(ss), int(se)), max(int(ss), int(se)), int(qs), int(qe), float(pid), int(ln), int(ql)))
        hits[g] = h

    # ---- annotated genes and their orthogroups ------------------------------
    gene_og = {}
    for og, r in members.items():
        for sp in ('S_solidus', 'S_cotti'):
            for pid in ids(r[sp]):
                gene_og[(sp, pid.rsplit('.', 1)[0])] = og
    gff = {g: genes_from_gff(genomes[g][1]) for g in genomes}

    # ---- classify -------------------------------------------------------------
    rows = []
    for group, og, targets in tests:
        key = f'{og}|{group}'
        if key not in queries:
            for t in targets:
                rows.append(dict(Group=group, Orthogroup=og, Genome=t, Query_species='NA', Query_protein='NA',
                                 Query_length='NA', Best_locus='NA', Locus_coverage_pct=0, Locus_identity_pct=0,
                                 Loci_ge50pct=0, Overlapping_genes='NA', Overlapping_gene_OG='NA',
                                 Classification='no_query_protein'))
            continue
        qsp, qid, qseq = queries[key]
        for t in targets:
            hs = sorted(hits[t].get(key, []))
            loci = []
            for s, st, en, qs, qe, pid, ln, ql in hs:
                if loci and loci[-1]['s'] == s and st - loci[-1]['end'] < a.locus_gap:
                    L = loci[-1]
                else:
                    L = dict(s=s, start=st, end=en, cov=set(), m=0.0, n=0); loci.append(L)
                L['end'] = max(L['end'], en); L['cov'].update(range(qs, qe + 1))
                L['m'] += pid * ln; L['n'] += ln
            qlen = len(qseq)
            for L in loci:
                L['pct'] = 100 * len(L['cov']) / qlen
                L['id'] = L['m'] / L['n'] if L['n'] else 0
            best = max(loci, key=lambda L: (L['pct'], L['id'])) if loci else None
            over, ogs = [], []
            if best:
                for gs, ge, gid in gff[t].get(best['s'], []):
                    if gs <= best['end'] and ge >= best['start']:
                        over.append(gid)
                        ogs.append(gene_og.get((t, gid), 'unassigned'))
            cov, ident = (best['pct'], best['id']) if best else (0, 0)
            if cov >= a.present_cov and ident >= a.min_id:
                if not over:
                    cls = 'present_unannotated'
                elif any(o != 'unassigned' and ids(members[o].get(qsp)) for o in ogs):
                    cls = 'possible_paralog'
                else:
                    cls = 'present_other_OG'
            elif cov >= a.partial_cov and ident >= a.min_id:
                cls = 'partial'
            else:
                cls = 'not_detected'
            rows.append(dict(Group=group, Orthogroup=og, Genome=t, Query_species=qsp, Query_protein=qid,
                             Query_length=qlen,
                             Best_locus=f"{best['s']}:{best['start']}-{best['end']}" if best else 'NA',
                             Locus_coverage_pct=round(cov, 1), Locus_identity_pct=round(ident, 1),
                             Loci_ge50pct=sum(L['pct'] >= 50 for L in loci),
                             Overlapping_genes=','.join(over) or '-', Overlapping_gene_OG=','.join(ogs) or '-',
                             Classification=cls))

    with summary_path.open('x', newline='') as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)

    # family-level verdict for the ancestral group: lost only if not detected in both genomes
    print('\nFamily x genome classification')
    tab = collections.Counter((r['Group'], r['Classification']) for r in rows)
    for g in ('ancestor', 'S_solidus', 'S_cotti'):
        print(g, {c: n for (gg, c), n in sorted(tab.items()) if gg == g})
    anc = collections.defaultdict(list)
    for r in rows:
        if r['Group'] == 'ancestor':
            anc[r['Orthogroup']].append(r['Classification'])
    both_absent = sum(all(c == 'not_detected' for c in v) for v in anc.values())
    print(f'\nAncestral families not detected in either genome (candidate true losses): {both_absent}/{len(anc)}')
    print(f'Wrote {summary_path}')


if __name__ == '__main__':
    main()
