#!/usr/bin/env python3
"""Annotate the 36 omega > 1 pairs from script 45 (standard library only).

Run: python3 49_annotate_dnds_candidates_v1.py --dnds-dir /path/to/dnds
Place the two uniform *.emapper.annotations under functional_annotations/
and release functional_annotation folders under S_solidus/ and S_cotti/
there. Optional --kegg-labels takes a Term/Description TSV for names only.
Joins use species and exact protein ID, not sequence verification. Blank
means no recorded annotation; COG S means function unknown. Pair-level
columns pool predictions; species-specific columns retain their sources.
No enrichment or selection test is performed.
"""
import argparse
import csv
import html
import re
from pathlib import Path

csv.field_size_limit(10000000)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--dnds-dir', type=Path, default=Path.home() / 'Desktop/comparative_genomics_figures/dnds')
parser.add_argument('--annotations', type=Path)
parser.add_argument('--kegg-labels', type=Path)
parser.add_argument('--out', type=Path, help='New directory; existing outputs are never overwritten')
args = parser.parse_args()
d = args.dnds_dir
root = args.annotations or d / 'functional_annotations'
o = args.out or d / 'omega36_annotations_v1'

def check(ok, message):
    if not ok:
        raise ValueError(message)

def read(p):
    with p.open() as h:yield from csv.DictReader((l for l in h if not l.startswith('##')),delimiter='\t')
def index(p,key='protein_id'):
    m={}
    for r in read(p):
        check(r[key] and r[key] not in m, f'Empty or duplicate ID in {p}: {r[key]}')
        m[r[key]]=r
    return m
s=root/'S_solidus/functional_annotation'
a=index(s/'Ssolidus_protein_function_master.tsv')
b=index(root/'S_cotti/functional_annotation/Scotti_filtered7.primary.evidence.tsv')
prod=index(s/'Ssolidus_product_name_assignment.tsv')
sp=['S_solidus','S_cotti']
egg=[index(root/(x+'.emapper.annotations'),'#query') for x in sp]
labels = args.kegg_labels or Path.home() / 'Desktop/focal_GO_KEGG_enrichment_all_v1/KEGG_all_tests.tsv'
names = {}
if args.kegg_labels or labels.is_file():
    for item in read(labels):
        names[item['Term']] = item['Description']

pairs = index(d / 'Ssol_Scot_omega_gt1.tsv', 'Orthogroup')
background = [t for t in read(d / 'yn00_filtered_all_pairs.tsv') if t['Pair'] == 'A_sol_cot']
for key in ('Orthogroup', 'Seq1', 'Seq2'):
    check(len(background) == len({t[key] for t in background}) == 6163, f'Unexpected background: {key}')
hits = {t['Orthogroup']:t for t in background if float(t['omega']) > 1}
check(len(hits) == 36 and hits.keys() == pairs.keys(), 'Candidate list differs from filtered omega > 1 pairs')
for og, t in hits.items():
    r = pairs[og]
    for i, species in enumerate(sp, 1):
        check(t[f'Seq{i}'] == species + '|' + r[species], f'Protein mismatch: {og}')
    for key in ('dN','dS','Aligned_codons','Protein_identity'):
        check(float(r[key]) == float(t[key]), f'{og}: inconsistent {key}')
    check(abs(float(t['omega']) - float(r['omega'])) < 0.000501, f'{og}: omega mismatch')
    r['omega'] = t['omega']

def join(*v):return '; '.join(dict.fromkeys(x for x in v if x and x!='-'))
def ids(pattern,*values):return join(*sorted(set(re.findall(pattern,' '.join(values)))))
data=[]
for r in sorted(pairs.values(), key=lambda t: -float(t['omega'])):
    x,y=[r[t] for t in sp];u,v=a[x],b[y]
    check(prod[x]['length_aa']==u['length_aa'] and v['primary_isoform']=='True', f'Release mismatch: {x}, {y}')
    e,f=[m.get(t,{}) for m,t in zip(egg,[x,y])]
    def values(k):
        return sorted({v for z in (e,f) for v in z.get(k,'').split(',') if v not in ('','-')})
    paths=sorted({'map'+p[-5:] for p in values('KEGG_Pathway') if re.fullmatch(r'(ko|map)[0-9]{5}',p)})
    r['Name']=join(*values('Preferred_name'))
    r['Description']=join(*values('Description'))
    r['KO']=join(*values('KEGG_ko'))
    r['GO_IDs']=join(*(set(values('GOs'))-{'GO:0008150','GO:0003674','GO:0005575'}))
    row={k:r[k] for k in ['Orthogroup',*sp,'omega','dN','dS']}
    row['EggNOG name']=r['Name']
    row['EggNOG description']=r['Description']
    row['Swiss-Prot products']=join(u['swissprot_product'],re.sub(r'^sp\|\S+\s+','',v['swissprot_title'].split(' OS=')[0]))
    row['Pfam IDs']=ids(r'PF[0-9]{5}',u['interpro_signature_accessions'],v['interpro_signatures'])
    row['InterPro IDs']=ids(r'IPR[0-9]{6}',u['interpro_accessions'],v['interpro_ids'])
    row['KEGG KO']=r['KO']
    row['KEGG pathways']=join(*(p+' '+names.get(p,'') for p in paths))
    row['EC']=join(*(z.get('EC','') for z in [e,f]))
    row['GO IDs']=ids(r'GO:[0-9]{7}',r['GO_IDs'],u['interpro_GO'],v['interpro_GOs'])
    row['Aligned codons']=r['Aligned_codons'];row['Protein identity']=r['Protein_identity']
    for label,z,w,sw,ip,pf,go in [('S. solidus',u,e,'swissprot_accession','interpro_accessions','interpro_signature_accessions','interpro_GO'),('S. cotti',v,f,'swissprot_subject','interpro_ids','interpro_signatures','interpro_GOs')]:
        for k,value in [('Length aa',z['length_aa']),('Swiss-Prot',z[sw]),('Swiss-Prot E',z['swissprot_evalue']),('InterPro',z[ip]),('InterPro description',z['interpro_descriptions']),('Pfam',ids(r'PF[0-9]{5}',z[pf])),('InterPro GO',ids(r'GO:[0-9]{7}',z[go])),('eggNOG record','Yes' if w else 'No')]:
            row[label+' '+k]=value
        for k in ['Preferred_name','Description','PFAMs','GOs','KEGG_ko','KEGG_Pathway','KEGG_Module','KEGG_Reaction','EC','COG_category']:
            row[label+' '+k]=join(w.get(k,''))
    data.append(row)
o.mkdir(parents=True,exist_ok=False)
with (o/'36_pairs_annotations.tsv').open('w') as h:
    w=csv.DictWriter(h,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
check(list(read(o/'36_pairs_annotations.tsv'))==data, 'TSV verification failed')
for k in list(data[0])[8:15]:print(k,sum(bool(r[k]) for r in data))
keys=list(data[0])[:4]+list(data[0])[6:15]
page='<meta charset="utf-8"><style>body{font:14px system-ui;margin:2%}table{border-collapse:collapse}th,td{padding:7px;border:1px solid #ccc;text-align:left;vertical-align:top}th{background:#eee;position:sticky;top:0}td:nth-child(n+5){min-width:145px}td:last-child div{max-height:95px;overflow:auto}</style><h2>36 orthologue pairs · S. solidus and S. cotti</h2><p>Union of annotations by protein ID. A hit may come from either species. Dashes indicate no recorded evidence. GO includes eggNOG and InterProScan. Scroll within long GO lists.</p><table><tr>'+''.join('<th>'+k+'</th>' for k in keys)+'</tr>'
(o/'36_pairs_annotations.html').write_text(page+''.join('<tr>'+''.join('<td><div>'+html.escape(r[k] or '—')+'</div></td>' for k in keys)+'</tr>' for r in data)+'</table>')
