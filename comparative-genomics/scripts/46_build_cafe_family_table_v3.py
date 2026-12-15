#!/usr/bin/env python3
"""Build the annotated table of CAFE expansions and contractions (Supplementary Table S4).

One row per family x branch (Schistocephalus ancestral branch, S. solidus, S. cotti)
with a nonzero inferred change. By default only families with family-wide P < 0.05
are kept (--all keeps every change). Columns: branch, direction, change, family P,
copy numbers in the 11 species, and consensus eggNOG name/description/Pfam from
members of all species. v2: genome-search (TBLASTN) and assessment columns removed.
v3: default eggNOG folder is the uniform 11-species set (eggnog_all11_uniform_links).
Writes <out>.tsv and, if openpyxl is installed, <out>.xlsx (title, table, notes).
Inputs are read-only.
"""
import argparse
import collections
import csv
import re
from pathlib import Path

ROOT = Path('/work/cyu/Schistocephalus_comparative_genomics')
G = ROOT / '07_gene_family'
RES = ROOT / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input/OrthoFinder/Results_Nov09'
CAFE = G / 'cafe5/runs/screening8_16.5Ma_k3_v2/02_gamma_k3'
SPECIES = ['S_solidus', 'S_cotti', 'D_latus', 'L_intestinalis', 'Spirometra_Aus1', 'S_proliferum',
           'H_microstoma', 'E_multilocularis', 'E_granulosus', 'T_solium', 'T_multiceps']
SHORT = {'S_solidus': 'S. sol', 'S_cotti': 'S. cot', 'D_latus': 'D. lat', 'L_intestinalis': 'L. int',
         'Spirometra_Aus1': 'Spir', 'S_proliferum': 'S. pro', 'H_microstoma': 'H. mic',
         'E_multilocularis': 'E. mul', 'E_granulosus': 'E. gra', 'T_solium': 'T. sol', 'T_multiceps': 'T. mul'}
BRANCH = {'ancestor': 'Schistocephalus ancestor', 'S_solidus': 'S. solidus', 'S_cotti': 'S. cotti'}


def tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter='\t'))


def read_cafe(path):
    with open(path) as h:
        r = csv.reader(h, delimiter='\t')
        hdr = [x.strip().lstrip('#') for x in next(r)]
        return hdr, {row[0]: dict(zip(hdr, row)) for row in r if row}


def resolve(stem):
    for ext in ('.tab', '.txt', '.tsv'):
        if (CAFE / (stem + ext)).exists():
            return CAFE / (stem + ext)
    raise SystemExit('Missing ' + stem)


def read_egg(path):
    out, hdr = {}, None
    with open(path) as h:
        for line in h:
            if line.startswith('##'):
                continue
            f = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                hdr = [x.lstrip('#') for x in f]
                continue
            d = dict(zip(hdr, f))
            out[d['query']] = (d.get('Preferred_name', '-'), d.get('Description', '-'), d.get('PFAMs', '-'))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--ancestor-table', type=Path,
                   default=G / 'three_branch_annotation_summary_v1/Schistocephalus_ancestor/ancestral_branch_family_summary.tsv')
    p.add_argument('--eggnog-dir', type=Path, default=ROOT / '05_functional_annotation/eggnog_all11_uniform_links')
    p.add_argument('--focal-eggnog-dir', type=Path, default=ROOT / '05_functional_annotation/eggnog_focal_uniform_v1')
    p.add_argument('--p', type=float, default=0.05)
    p.add_argument('--all', action='store_true', help='keep all changes regardless of family P')
    p.add_argument('--out', type=Path, default=G / 'Table_S4_CAFE_families_v3')
    a = p.parse_args()
    for ext in ('.tsv', '.xlsx'):
        if a.out.with_suffix(ext).exists():
            raise SystemExit(f'{a.out.with_suffix(ext)} exists')

    ch_hdr, change = read_cafe(resolve('Gamma_change'))
    fr_hdr, famres = read_cafe(resolve('Gamma_family_results'))
    pcol = [h for h in fr_hdr if h.lower().startswith('pvalue')][0]
    counts = {r['Orthogroup']: r for r in tsv(RES / 'Orthogroups/Orthogroups.GeneCount.tsv')}
    members = {r['Orthogroup']: r for r in tsv(RES / 'Orthogroups/Orthogroups.tsv')}

    # branch changes
    entries = []
    for sp in ('S_solidus', 'S_cotti'):
        col = [h for h in ch_hdr if h.startswith(sp + '<')][0]
        for og, r in change.items():
            c = int(r[col])
            if c:
                entries.append((sp, og, c))
    anc = tsv(a.ancestor_table)
    ccol = [k for k in anc[0] if 'change' in k.lower()]
    for r in anc:
        c = int(r[ccol[0]]) if ccol and r[ccol[0]] not in ('', 'NA') else (1 if r['Direction'] == 'Expansion' else -1)
        entries.append(('ancestor', r['Orthogroup'], c))

    def pval(og):
        try:
            return float(famres[og][pcol])
        except (KeyError, ValueError):
            return float('nan')
    if not a.all:
        entries = [e for e in entries if pval(e[1]) < a.p]

    # annotation from all species
    egg = {}
    for sp in SPECIES:
        path = (a.focal_eggnog_dir / sp / f'{sp}.emapper.annotations') if sp in ('S_solidus', 'S_cotti') \
            else (a.eggnog_dir / f'{sp}.emapper.annotations')
        egg[sp] = read_egg(path)

    def annotate(og):
        names, descs, pfams = collections.Counter(), collections.Counter(), collections.Counter()
        for sp in SPECIES:
            for pid in [x.strip() for x in (members.get(og, {}).get(sp) or '').split(',') if x.strip()]:
                if pid in egg[sp]:
                    n, d, pf = egg[sp][pid]
                    if n not in ('-', ''):
                        names[n] += 1
                    if d not in ('-', ''):
                        descs[d] += 1
                    for x in pf.split(','):
                        if x not in ('-', ''):
                            pfams[x] += 1
        top = lambda c, k=1: ', '.join(x for x, _ in c.most_common(k)) if c else '–'
        return top(names, 2), top(descs), top(pfams, 3)

    rows = []
    order = {'ancestor': 0, 'S_solidus': 1, 'S_cotti': 2}
    for group, og, c in sorted(entries, key=lambda e: (order[e[0]], e[2] < 0, pval(e[1]), e[1])):
        name, desc, pfam = annotate(og)
        row = {'Branch': BRANCH[group], 'Direction': 'Expansion' if c > 0 else 'Contraction',
               'Orthogroup': og, 'Change': c, 'Family-wide P': pval(og)}
        for sp in SPECIES:
            row[SHORT[sp]] = int(counts[og][sp]) if og in counts else None
        row.update({'Gene name': name, 'Description': desc, 'Pfam': pfam})
        rows.append(row)

    with a.out.with_suffix('.tsv').open('x', newline='') as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)
    print(f'{len(rows)} rows ->', a.out.with_suffix('.tsv'))
    print(collections.Counter((r['Branch'], r['Direction']) for r in rows))

    try:
        import openpyxl
        from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
    except ImportError:
        print('openpyxl not installed; TSV only')
        return
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = 'Table S4'
    thr = 'all inferred changes' if a.all else f'families with family-wide P < {a.p}'
    ws['A1'] = f'Supplementary Table S4. Gene families with inferred expansions or contractions on Schistocephalus branches ({thr}).'
    ws['A1'].font = Font(bold=True)
    hdr = list(rows[0]); ws.append(hdr)
    for r in rows:
        ws.append([r[k] for k in hdr])
    thin = Side(style='thin')
    for c in ws[2]:
        c.font = Font(bold=True); c.fill = PatternFill('solid', fgColor='F2F2F2')
        c.alignment = Alignment(wrap_text=True, vertical='center'); c.border = Border(top=thin, bottom=thin)
    last = ws.max_row
    for c in ws[last]:
        c.border = Border(bottom=thin)
    for row in ws.iter_rows(min_row=3, max_row=last):
        row[4].number_format = '0.000'
        for c in row:
            c.alignment = Alignment(vertical='top', wrap_text=c.column_letter in 'QRS')
    widths = [22, 11, 11, 7, 9] + [6] * 11 + [14, 30, 18]
    for i, wdt in enumerate(widths, 1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = wdt
    ws.freeze_panes = 'D3'
    notes = [
        'Changes and family-wide P values from CAFE5 (gamma model, k = 3; eight species). Family-wide P tests the whole family across the tree, not individual branches; P values were not corrected for multiple testing. P = 0 indicates values below the simulation resolution.',
        'Copy numbers are OrthoFinder counts for all 11 species; D. latus, L. intestinalis and S. proliferum were not included in CAFE5.',
        'Gene name, description and Pfam: most frequent eggNOG annotations among members from all species.',
    ]
    for i, t in enumerate(notes):
        ws.cell(row=last + 2 + i, column=1, value=t)
    wb.save(a.out.with_suffix('.xlsx'))
    print('->', a.out.with_suffix('.xlsx'))


if __name__ == '__main__':
    main()
