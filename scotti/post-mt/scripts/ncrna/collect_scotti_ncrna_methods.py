#!/usr/bin/env python3
"""Summarize existing ncRNA outputs for Methods; never run scans or edit sources."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import unquote


def checksum(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def read_features(path):
    rows=[]
    with path.open() as f:
        for line in f:
            if line.startswith('##FASTA'):break
            if not line.strip() or line.startswith('#'):continue
            fields=line.rstrip('\n').split('\t')
            if len(fields)!=9:raise ValueError('Malformed GFF: '+str(path))
            attributes={k:unquote(v) for k,v in
                        (s.split('=',1) for s in fields[8].split(';') if '=' in s)}
            rows.append((fields,attributes))
    ids=[a.get('ID') for f,a in rows]
    if None in ids or len(set(ids))!=len(ids):
        raise ValueError('Missing or repeated feature IDs')
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('/work/cyu/annotation/scotti-annotation'))
    p.add_argument('--db',type=Path,default=Path('/work/cyu/databases/rfam'))
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.out.exists():raise FileExistsError('Choose a new output directory: '+str(a.out))
    base=a.root/'results/ncrna_v1'
    candidate=base/'05_ncrna_candidate_v1'
    gff=candidate/'Scotti_nuclear.ncRNA.combined.candidate.gff3'
    summary_path=candidate/'summary.json'
    summary=json.loads(summary_path.read_text())
    rows=read_features(gff)
    n_trna=sum(f[2]=='tRNA' for f,at in rows)
    if (len(rows),n_trna)!=(3681,344):
        raise ValueError(f'Unexpected selected baseline counts: {len(rows)}, {n_trna}')
    if summary['combined_candidate_features']!=len(rows) or summary['Rfam_core_candidate_features']!=len(rows)-n_trna:
        raise ValueError('GFF/summary count disagreement')
    family=Counter(at.get('Name',f[2]) for f,at in rows if f[2]!='tRNA')
    if dict(sorted(family.items()))!=dict(sorted(summary['Rfam_core_families'].items())):
        raise ValueError('GFF/summary Rfam family disagreement')
    composition=Counter()
    for f,at in rows:
        name=at.get('Name','')
        if f[2] in {'tRNA','rRNA','snRNA','snoRNA'}:category=f[2]
        elif name=='mir-71':category='miRNA_precursor_homology'
        elif name=='RNaseP_nuc':category='RNase_P_RNA'
        elif name=='Metazoa_SRP':category='SRP_RNA'
        else:category='other_ncRNA'
        composition[category]+=1
    raw=base/'02_rfam/Scotti_nuclear.rfam.tblout'
    footer=[]
    with raw.open() as f:
        for line in f:
            if line.startswith('#'):footer.append(line.rstrip())
    provenance=[]
    for folder in [base/'01_trnascan',base/'01b_trnascan_breakdown',
                   base/'03b_trna_highconfidence_breakdown',base/'02_rfam',a.db]:
        if not folder.is_dir():continue
        for path in sorted(folder.iterdir()):
            if not path.is_file() or path==raw:continue
            name=path.name.lower()
            if not (path.suffix.lower() in {'.log','.txt','.json'} or
                    any(k in name for k in ['readme','release','version','provenance'])):continue
            with path.open('rb') as f:
                content=f.read(1024*1024)
                if path.stat().st_size>len(content):
                    f.seek(max(0,path.stat().st_size-65536));content+=b'\n'+f.read()
            for line in content.decode(errors='replace').splitlines():
                if re.search(r'tRNAscan|Infernal|cmscan|Rfam|High confidence set|Total tRNA|Possible pseudogenes|secondary cutoffs|tertiary filter|isotype',line,re.I):
                    provenance.append(dict(source=str(path),line=line[:1500]))
    infernal=[]
    if any(re.search(r'program.*cmscan',s,re.I) for s in footer):
        infernal=sorted(set(m.group(1) for s in footer
                          if (m:=re.search(r'^#\s*Version\s*:\s*([\d.]+)',s,re.I))))
    result=dict(status='existing_outputs_only_no_scans_or_source_changes',
                candidate_features=len(rows),composition=dict(sorted(composition.items())),
                Rfam_core_families=dict(sorted(family.items())),
                Infernal_versions_from_original_tblout=infernal,
                Rfam_release='not_assigned_without_explicit_original_database_provenance',
                warning='Current installations and a database model count cannot establish the historical scan database release.',
                selected_candidate_summary=summary)
    a.out.mkdir(parents=True)
    (a.out/'methods_evidence.json').write_text(json.dumps(result,indent=2)+'\n')
    (a.out/'cmscan_original_header_footer.txt').write_text('\n'.join(footer)+'\n')
    with (a.out/'version_provenance_lines.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['source','line'],delimiter='\t');w.writeheader();w.writerows(provenance)
    with (a.out/'composition.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['category','candidate_loci']);w.writerows(sorted(composition.items()))
    sources=[gff,summary_path,raw]
    for path in [base/'04_trna_candidate_v1/summary.json',base/'06_ncrna_repeat_context_v1/summary.json']:
        if path.is_file():
            (a.out/path.parent.name).mkdir()
            (a.out/path.parent.name/'summary.json').write_text(path.read_text())
            sources.append(path)
    with (a.out/'input.SHA256SUMS').open('w') as f:
        for path in sources:f.write(f'{checksum(path)}  {path}\n')
    print(json.dumps(result,indent=2))
    print('Output:',a.out)


if __name__=='__main__':
    main()
