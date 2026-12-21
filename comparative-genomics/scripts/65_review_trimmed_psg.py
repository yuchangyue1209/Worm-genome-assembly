#!/usr/bin/env python3
"""Review B4 trim10 positives against original B4 PAML, aBSREL and window QC.
Annotations are focal-species predictions joined by exact ID, not sequence validation.
"""
import argparse, csv, math, re
from pathlib import Path

csv.field_size_limit(10**7)
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--dnds',type=Path,default=Path.home()/'Desktop/comparative_genomics_figures/dnds')
ap.add_argument('--out',type=Path)
args=ap.parse_args()
d=args.dnds
out=args.out or d/'trim10_review_v1'

def read(path):
    with path.open() as f:
        yield from csv.DictReader((l for l in f if not l.startswith('##')),delimiter='\t')

def index(path,*keys):
    data={}
    for r in read(path):
        k=tuple(r[x] for x in keys)
        if k in data: raise ValueError((path,k))
        data[k]=r
    return data

def save(name,rows):
    with (out/name).open('x') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t')
        w.writeheader()
        w.writerows(rows)

trim=index(d/'codeml_trim10_all_tests.tsv','dataset','foreground','OG')
paml=index(d/'codeml_B4.tsv','Orthogroup')
hy=index(d/'hyphy_B4.tsv','Orthogroup')
qc=index(d.parent/'tables/alignment_window_screen_v2.tsv','Orthogroup','Species')
root=d/'functional_annotations'
tables={'S_solidus':'Ssolidus_protein_function_master.tsv','S_cotti':'Scotti_filtered7.primary.evidence.tsv'}
all_hits=[]
summary=[]
for s,file in tables.items():
    ann=index(root/s/'functional_annotation'/file,'protein_id')
    egg=index(root/(s+'.emapper.annotations'),'#query')
    cohort=[r for (b,t,g),r in trim.items() if b=='B4' and t==s]
    valid=sorted([r for r in cohort if r['status']=='ok'],key=lambda r:float(r['P']))
    q=1
    for i in reversed(range(len(valid))):
        r=valid[i]
        q=min(q,float(r['P'])*len(valid)/(i+1))
        if not math.isclose(q,float(r['BH']),abs_tol=1e-12): raise ValueError(r)
    hits=[]
    for r in valid:
        if float(r['BH'])>=.05: continue
        g=r['OG']
        a=paml[g,]
        h=hy[g,]
        def ids(z): return dict(zip(z['Species'].split(','),z['Proteins'].split(',')))
        protein=ids(a)[s]
        orig=float(a['FDR_PSG_'+s])
        if ids(a)!=ids(h) or orig!=float(r['original_BH']) or a['Codons']!=r['original_codons']:
            raise ValueError(g)
        hf=h['absrel_FDR_'+s]
        supported=hf not in ('','NA') and float(hf)<.05
        screen=qc.get((g,s),{})
        windows=screen.get('n_flagged_windows','NA') if screen.get('status')=='ok' else 'NA'
        passed=windows=='0'
        z=ann[protein,]
        e=egg.get((protein,),{})
        solid=s=='S_solidus'
        swiss=z['swissprot_product'] if solid else z['swissprot_title'].split(' OS=')[0]
        pf=z['interpro_signature_accessions' if solid else 'interpro_signatures']
        row=dict(Species=s,OG=g,Protein=protein,Priority=int(orig<.05 and supported and passed),
                 Original_BH=orig,Trimmed_BH=r['BH'],HyPhy_BH=hf,HyPhy_support=int(supported),
                 Flagged_windows=windows,Screen_pass=int(passed),Trimmed_codons=r['trimmed_codons'],
                 Short_under_100=int(int(r['trimmed_codons'])<100),Original_codons=a['Codons'],HyPhy_codons=h['Codons'],
                 SwissProt=swiss,Name=e.get('Preferred_name',''),Description=e.get('Description',''),
                 Pfam=';'.join(sorted(set(re.findall(r'PF\d{5}',pf)))),InterPro=z['interpro_descriptions'],
                 InterPro_GO=z['interpro_GO' if solid else 'interpro_GOs'],EggNOG_GO=e.get('GOs',''),
                 KO=e.get('KEGG_ko',''),KEGG_pathway=e.get('KEGG_Pathway',''))
        hits.append(row)
    hits.sort(key=lambda z:(-z['Priority'],float(z['Trimmed_BH'])))
    all_hits.extend(hits)
    stats=dict(Species=s,Successful=len(valid),Failed=len(cohort)-len(valid),Trimmed_hits=len(hits),
               Also_original=sum(z['Original_BH']<.05 for z in hits),
               Also_HyPhy=sum(z['HyPhy_support'] for z in hits),
               All_three=sum(z['Original_BH']<.05 and z['HyPhy_support'] for z in hits),
               Screen_pass=sum(z['Screen_pass'] for z in hits),Priority=sum(z['Priority'] for z in hits))
    summary.append(stats)
    print(stats)
out.mkdir(parents=True)
save('summary.tsv',summary)
save('all_candidates.tsv',all_hits)
priority=[z for z in all_hits if z['Priority']]
if priority:
    save('priority.tsv',priority)
for s in tables:
    save(s+'.tsv',[z for z in all_hits if z['Species']==s])
print('Unique OGs:',len({r['OG'] for r in all_hits}))
