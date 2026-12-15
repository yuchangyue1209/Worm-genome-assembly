#!/usr/bin/env python3
"""Step 2a of the dN/dS analysis: pairwise dN, dS and dN/dS with PAML yn00.

For every <OG>.pep.fa / <OG>.cds.fa pair in --set-dir (two sequences each, from step 1):
  MAFFT (--auto) protein alignment -> PAL2NAL codon alignment (-nogap) -> yn00.
Reports the Yang & Nielsen (2000) estimates.

Usage (in the dnds_paml environment):
  python3 44_dnds_pairwise_yn00_v1.py --set-dir 09_dnds/01_orthologs_v1/A_sol_cot \
      --out 09_dnds/02_yn00_v1/A_sol_cot --threads 16
Writes <out>/yn00_results.tsv and <out>/work/<OG>/ (alignments, yn00 output).
Refuses to write into an existing output directory.
"""
import argparse, re, shutil, subprocess, sys
from multiprocessing import Pool
from pathlib import Path

YN_LINE = re.compile(r'^\s*2\s+1\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+|nan)\s+'
                     r'([-\d.]+)\s+\+-\s+([-\d.]+)\s+([-\d.]+)\s+\+-\s+([-\d.]+)')
CTL = """seqfile = codon.phy
outfile = yn
verbose = 0
icode = 0
weighting = 0
commonf3x4 = 0
"""
COLS = ['Orthogroup', 'Seq1', 'Seq2', 'Aligned_codons', 'Protein_identity',
        'S', 'N', 't', 'kappa', 'omega', 'dN', 'dN_SE', 'dS', 'dS_SE', 'Status']


def fasta(p):
    out, name = [], None
    for line in open(p):
        line = line.strip()
        if line.startswith('>'): name = line[1:]; out.append([name, ''])
        elif line: out[-1][1] += line
    return out


def run_one(args):
    og, set_dir, work = args
    d = work / og; d.mkdir(parents=True)
    pep, cds = fasta(set_dir / f'{og}.pep.fa'), fasta(set_dir / f'{og}.cds.fa')
    names = [n for n, _ in pep]
    with open(d / 'pep.fa', 'w') as f:
        for i, (_, s) in enumerate(pep, 1): f.write(f'>s{i}\n{s}\n')
    with open(d / 'cds.fa', 'w') as f:
        for i, (_, s) in enumerate(cds, 1): f.write(f'>s{i}\n{s}\n')
    row = {'Orthogroup': og, 'Seq1': names[0], 'Seq2': names[1]}
    try:
        aln = subprocess.run(['mafft', '--auto', '--quiet', 'pep.fa'], cwd=d, capture_output=True, text=True, check=True).stdout
        (d / 'pep.aln').write_text(aln)
        a = [s for _, s in fasta(d / 'pep.aln')]
        pairs = [(x, y) for x, y in zip(a[0], a[1]) if x != '-' and y != '-']
        row['Protein_identity'] = f'{sum(x == y for x, y in pairs) / len(pairs):.4f}' if pairs else 'NA'
        phy = subprocess.run(['pal2nal.pl', 'pep.aln', 'cds.fa', '-output', 'paml', '-nogap', '-codontable', '1'],
                             cwd=d, capture_output=True, text=True, check=True).stdout
        (d / 'codon.phy').write_text(phy)
        first = phy.split('\n', 1)[0].split()
        row['Aligned_codons'] = int(first[1]) // 3 if len(first) > 1 else 0
        (d / 'yn00.ctl').write_text(CTL)
        subprocess.run(['yn00', 'yn00.ctl'], cwd=d, capture_output=True, text=True, check=True)
        txt = (d / 'yn').read_text()
        sec = txt.split('Yang & Nielsen (2000) method', 1)
        m = None
        if len(sec) == 2:
            for line in sec[1].splitlines():
                m = YN_LINE.match(line)
                if m: break
        if not m: row['Status'] = 'yn00_parse_failed'; return row
        for k, v in zip(['S', 'N', 't', 'kappa', 'omega', 'dN', 'dN_SE', 'dS', 'dS_SE'], m.groups()): row[k] = v
        row['Status'] = 'ok'
    except subprocess.CalledProcessError as e:
        row['Status'] = f'failed:{Path(e.cmd[0]).name}'
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--set-dir', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--threads', type=int, default=8)
    a = ap.parse_args()
    for t in ('mafft', 'pal2nal.pl', 'yn00'):
        if not shutil.which(t): sys.exit(f'{t} not found; activate the dnds_paml environment')
    if a.out.exists(): sys.exit(f'{a.out} exists; choose a new --out')
    ogs = sorted(p.name[:-7] for p in a.set_dir.glob('*.pep.fa'))
    if not ogs: sys.exit(f'no *.pep.fa in {a.set_dir}')
    work = a.out / 'work'; work.mkdir(parents=True)
    print(f'{len(ogs)} orthogroups, {a.threads} threads')
    with Pool(a.threads) as pool, open(a.out / 'yn00_results.tsv', 'w') as fh:
        fh.write('\t'.join(COLS) + '\n')
        n = 0
        for row in pool.imap_unordered(run_one, [(og, a.set_dir, work) for og in ogs], chunksize=8):
            fh.write('\t'.join(str(row.get(c, 'NA')) for c in COLS) + '\n'); n += 1
            if n % 500 == 0: print(n, 'done', flush=True)
    print('->', a.out / 'yn00_results.tsv')


if __name__ == '__main__':
    main()
