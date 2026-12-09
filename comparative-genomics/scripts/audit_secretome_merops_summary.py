#!/usr/bin/env python3
"""Export explicit unique-protein MEROPS counts without changing completed outputs."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path


def audit(run):
    merops=run/'merops'
    annotation=merops/'merops_confirmed_secretome_annotations_all_species.tsv'
    summary=merops/'merops_confirmed_secretome_summary_all_species.tsv'
    with summary.open() as f:
        old=list(csv.DictReader(f,delimiter='\t'))
    species=[r['Species'] for r in old]
    if not species or len(species)!=len(set(species)): raise ValueError('Missing or duplicated summary species')
    groups={sp:defaultdict(set) for sp in species};seen=set();unknown=[]
    with annotation.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            sp,pid,cls=row['Species'],row['Protein_ID'],row['MEROPS_class']
            if sp not in groups or not pid or cls not in {'Protease','Protease_inhibitor','Unclassified'}:
                raise ValueError(f'Unexpected annotation: {sp}/{pid}/{cls}')
            if (sp,pid) in seen: raise ValueError(f'Repeated species/protein ID: {sp}/{pid}')
            seen.add((sp,pid));groups[sp][cls].add(pid)
            if cls=='Unclassified': unknown.append(row)
    rows=[]
    for original in old:
        sp=original['Species'];g=groups[sp]
        p,i,u=g['Protease'],g['Protease_inhibitor'],g['Unclassified']
        r=dict(Species=sp,Protease=len(p),Protease_inhibitor=len(i),Classified_total=len(p|i),Unclassified=len(u),All_MEROPS_hits=len(p|i|u))
        for key in ['Protease','Protease_inhibitor','Unclassified']:
            if int(original[key])!=r[key]: raise ValueError(f'Summary mismatch: {sp}/{key}')
        for oldkey,newkey in [('Total','Classified_total'),('Classified_total','Classified_total'),('All_MEROPS_hits','All_MEROPS_hits')]:
            if oldkey in original and int(original[oldkey])!=r[newkey]: raise ValueError(f'Summary mismatch: {sp}/{oldkey}')
        idsfile=run/'integrated_final'/f'{sp}.classical_secretome.ids'
        ids=[x.strip() for x in idsfile.read_text().splitlines() if x.strip()]
        if len(ids)!=len(set(ids)) or not (p|i|u)<=set(ids): raise ValueError(f'Classical-secretome ID mismatch: {sp}')
        rows.append(r)
    return rows,unknown,[annotation,summary]+[run/'integrated_final'/f'{sp}.classical_secretome.ids' for sp in species]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.out.resolve()==a.run.resolve() or a.run.resolve() in a.out.resolve().parents:
        raise ValueError('Audit output must be outside the completed run')
    if a.out.exists(): raise FileExistsError(a.out)
    rows,unknown,inputs=audit(a.run)
    a.out.mkdir(parents=True)
    with (a.out/'merops_summary.explicit_counts.tsv').open('x') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    (a.out/'unclassified_review.json').write_text(json.dumps(unknown,indent=2)+'\n')
    hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    (a.out/'audit.json').write_text(json.dumps(dict(status='passed',species=len(rows),duplicate_IDs=0,class_overlap=0,source_files_modified=False,input_sha256=hashes),indent=2)+'\n')
    print('PASS: unique IDs, category counts and classical-secretome membership')
    print('Output:',a.out)

if __name__=='__main__':main()
