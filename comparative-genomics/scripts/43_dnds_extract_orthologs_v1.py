#!/usr/bin/env python3
"""Step 1 of the dN/dS analysis: extract one-to-one orthologues and their CDS.

Sets written (each OG kept only if every listed species has exactly one protein):
  A_sol_cot   S_solidus, S_cotti                               (pairwise yn00)
  B4          S_solidus, S_cotti, Spirometra_Aus1, S_proliferum (branch-site, main)
  B6          B4 + D_latus, L_intestinalis                      (branch-site, sensitivity)
  A_spir_spro, A_emul_egra, A_tsol_tmul                         (reference pairs for yn00)

For every member the CDS is translated and compared with the OrthoFinder input protein;
an OG is written only if all members match. Optionally drops OGs listed in --exclude-ogs
(e.g. the 18 orthogroups with S. cotti TE-associated proteins).

Output: <out>/<set>/<OG>.cds.fa and .pep.fa, <out>/member_check.tsv, <out>/summary.tsv
Standard library only. Refuses to write into an existing output directory.
"""
import argparse, csv, glob, re, sys
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path('/work/cyu/Schistocephalus_comparative_genomics')
RUN = BASE / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input'
OGTSV = RUN / 'OrthoFinder/Results_Nov09/Orthogroups/Orthogroups.tsv'
STD = BASE / '02_standardized_data/cds'
CDS_DEFAULT = {
    'S_cotti': '/work/shared/Scotti_release_v1.0_preNCBI_20261118/annotation/Scotti_nuclear.CDS.all_isoforms.v1.0.fa',
    'S_solidus': None,  # searched in the S. solidus release directory
    'S_proliferum': str(STD / 'S_proliferum.fasta'),
    'Spirometra_Aus1': str(STD / 'Spirometra_Aus1.fasta'),
    'D_latus': str(STD / 'D_latus.fasta'),
    'L_intestinalis': str(STD / 'L_intestinalis.fasta'),
    'E_multilocularis': str(STD / 'E_multilocularis.fasta'),
    'E_granulosus': str(STD / 'E_granulosus.fasta'),
    'T_solium': str(STD / 'T_solium.fasta'),
    'T_multiceps': str(STD / 'T_multiceps.fasta'),
}
SETS = {'A_sol_cot': ['S_solidus', 'S_cotti'],
        'B4': ['S_solidus', 'S_cotti', 'Spirometra_Aus1', 'S_proliferum'],
        'B6': ['S_solidus', 'S_cotti', 'Spirometra_Aus1', 'S_proliferum', 'D_latus', 'L_intestinalis'],
        # reference pairs for the pairwise comparison
        'A_spir_spro': ['Spirometra_Aus1', 'S_proliferum'],
        'A_emul_egra': ['E_multilocularis', 'E_granulosus'],
        'A_tsol_tmul': ['T_solium', 'T_multiceps']}

B = 'TCAG'
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}


def translate(s):
    s = s.upper().replace('U', 'T')
    return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - len(s) % 3, 3))


def read_fasta(p):
    name, hdr, buf = None, None, []
    with open(p) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if name is not None: yield name, hdr, ''.join(buf)
                hdr = line[1:]; name = hdr.split()[0]; buf = []
            else:
                buf.append(line.strip())
    if name is not None: yield name, hdr, ''.join(buf)


def cds_index(path):
    idx = {}
    for name, hdr, seq in read_fasta(path):
        keys = {name, name.replace('lcl|', '')}
        m = re.search(r'\[protein_id=([^\]]+)\]', hdr)
        if m: keys.add(m.group(1))
        if re.fullmatch(r'ANN\d+', name): keys.add(name + '-RA')
        for k in keys: idx.setdefault(k, seq)
    return idx


def find_solidus_cds():
    hits = [p for p in glob.glob('/work/shared/Ssolidus_release_v1.0_preNCBI_20260831/**/*', recursive=True)
            if re.search(r'cds', Path(p).name, re.I) and re.search(r'\.(fa|fasta|fna)(\.gz)?$', p)]
    hits = [h for h in hits if not h.endswith('.gz')]
    if not hits: sys.exit('No S. solidus CDS FASTA found in the release directory; pass --cds S_solidus=<path>')
    hits.sort(key=lambda h: ('longest' not in h.lower(), len(h)))
    print('S_solidus CDS candidates:', *hits, sep='\n  '); return hits[0]


def check(cds, pep):
    if cds is None: return 'no_cds'
    if len(cds) % 3: return 'cds_not_multiple_of_3'
    t = translate(cds).rstrip('*'); p = pep.rstrip('*').upper()
    if '*' in t: return 'internal_stop'
    if t == p: return 'ok'
    if len(t) == len(p) and t[1:] == p[1:]: return 'ok'  # alternative start codon
    if len(t) == len(p) and all(a == b or b == 'X' or a == 'X' for a, b in zip(t, p)): return 'ok'
    return 'translation_mismatch'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=Path, default=BASE / '09_dnds/01_orthologs_v1')
    ap.add_argument('--cds', action='append', default=[], help='SPECIES=path to override a CDS file')
    ap.add_argument('--exclude-ogs', type=Path, help='file with one orthogroup ID per line to drop')
    a = ap.parse_args()
    if a.out.exists(): sys.exit(f'{a.out} exists; choose a new --out')
    cdsp = dict(CDS_DEFAULT)
    for kv in a.cds:
        k, v = kv.split('=', 1); cdsp[k] = v
    if cdsp['S_solidus'] is None: cdsp['S_solidus'] = find_solidus_cds()
    excl = set()
    if a.exclude_ogs: excl = {l.strip() for l in open(a.exclude_ogs) if l.strip()}

    species = sorted({s for v in SETS.values() for s in v})
    rows = list(csv.reader(open(OGTSV), delimiter='\t')); hdr = rows[0]; col = {h: i for i, h in enumerate(hdr)}
    mem = {r[0]: {sp: [x for x in r[col[sp]].split(', ') if x] for sp in species} for r in rows[1:]}

    pep, cdi = {}, {}
    for sp in species:
        pep[sp] = {n: s for n, _, s in read_fasta(RUN / f'{sp}.faa')}
        cdi[sp] = cds_index(cdsp[sp])
        print(f'{sp}: {len(pep[sp])} proteins, {len(cdi[sp])} CDS keys from {cdsp[sp]}')

    a.out.mkdir(parents=True)
    status = {}
    with open(a.out / 'member_check.tsv', 'w') as fh:
        fh.write('Species\tProtein_ID\tStatus\n')
        for sp in species:
            for pid, s in pep[sp].items():
                st = check(cdi[sp].get(pid), s); status[(sp, pid)] = st
                fh.write(f'{sp}\t{pid}\t{st}\n')
    for sp in species:
        c = Counter(v for (s, _), v in status.items() if s == sp)
        print(sp, dict(c))

    summ = []
    for name, sps in SETS.items():
        d = a.out / name; d.mkdir()
        cand = [og for og, m in mem.items() if all(len(m[sp]) == 1 for sp in sps)]
        n_ex = sum(og in excl for og in cand); cand = [og for og in cand if og not in excl]
        good = [og for og in cand if all(status[(sp, mem[og][sp][0])] == 'ok' for sp in sps)]
        for og in good:
            with open(d / f'{og}.cds.fa', 'w') as fc, open(d / f'{og}.pep.fa', 'w') as fp:
                for sp in sps:
                    pid = mem[og][sp][0]
                    fc.write(f'>{sp}|{pid}\n{cdi[sp][pid].upper()}\n')
                    fp.write(f'>{sp}|{pid}\n{pep[sp][pid].rstrip("*")}\n')
        summ.append((name, ','.join(sps), len(cand) + n_ex, n_ex, len(cand), len(good)))
        print(f'{name}: one-to-one OGs {len(cand) + n_ex}, excluded {n_ex}, all members CDS-verified {len(good)}')
    with open(a.out / 'summary.tsv', 'w') as fh:
        fh.write('Set\tSpecies\tOne_to_one_OGs\tExcluded\tAfter_exclusion\tWritten\n')
        for r in summ: fh.write('\t'.join(map(str, r)) + '\n')
    with open(a.out / 'cds_sources.tsv', 'w') as fh:
        for sp in species: fh.write(f'{sp}\t{cdsp[sp]}\n')


if __name__ == '__main__':
    main()
