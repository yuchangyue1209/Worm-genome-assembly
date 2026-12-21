#!/usr/bin/env python3
"""Sensitivity analysis for script 48. Preflight by default; --run writes a new directory.
Trim ceil(L/10) codons per end of the actual PAML input, not raw protein ends.
Only branch-site tests, not REG or HyPhy. Uses the original chi-square(1) convention.
"""
import argparse, csv, math, re, shutil, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

FOCAL = ('S_solidus','S_cotti')
ROOT = Path('/work/cyu/Schistocephalus_comparative_genomics/09_dnds')

def trim(text, names, L):
    head, body = text.strip().split('\n',1)
    if list(map(int,head.split())) != [len(names),3*L]:
        raise ValueError('PAML dimensions differ from original table')
    tokens = body.split()
    seqs = {}
    for word in tokens:
        if word in names and word not in seqs:
            key = word
            seqs[key] = ''
        elif seqs and re.fullmatch('[ACGTRYSWKMBDHVN?-]+',word,re.I):
            seqs[key] += word
        else:
            raise ValueError('Unexpected sequence token: '+word[:40])
    k = (L+9)//10
    if set(seqs)!=set(names) or any(len(v)!=3*L for v in seqs.values()) or L<=0:
        raise ValueError('Invalid PAML sequence names or lengths')
    if L<=2*k:
        return None
    return f'{len(names)} {3*(L-2*k)}\n'+''.join(f'{n}\n{v[3*k:-3*k]}\n' for n,v in seqs.items())

def bh(rows):
    valid=sorted((r for r in rows if r['status']=='ok'), key=lambda r:r['P'])
    q=1.
    for i in reversed(range(len(valid))):
        q=min(q, valid[i]['P']*len(valid)/(i+1))
        valid[i]['BH']=q
        valid[i]['significant']=int(q<.05)

def save(path,rows):
    with path.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t')
        w.writeheader()
        w.writerows(rows)

def prepare(src,r):
    names=r['Species'].split(',')
    phy=trim((src/'codon.phy').read_text(),names,int(r['Codons']))
    files={'codon.phy':phy}
    for s in FOCAL:
        tree='tree_'+s+'.nwk'
        t=(src/tree).read_text()
        if t.count('#1')!=1 or not re.search(r'\b'+s+r'\s*#1',t):
            raise ValueError('Wrong foreground: '+tree)
        files[tree]=t
        for m in ('null','alt'):
            name='bsA_'+m+'_'+s
            ctl=(src/(name+'.ctl')).read_text()
            params=dict(line.strip().split('=',1)[0].strip() and tuple(x.strip() for x in line.split('=',1)) for line in ctl.splitlines() if '=' in line)
            expected=dict(seqfile='codon.phy',treefile=tree,outfile=name+'.out',model='2',NSsites='2',fix_omega=str(int(m=='null')))
            if any(params.get(k)!=v for k,v in expected.items()):
                raise ValueError('Unexpected control file: '+name)
            files[name+'.ctl']=ctl
    return files

def fit(folder,name):
    with (folder/(name+'.log')).open('w') as log:
        subprocess.run(['codeml',name+'.ctl'],cwd=folder,stdout=log,stderr=subprocess.STDOUT,timeout=3600)
    text=(folder/(name+'.out')).read_text(errors='replace')
    m=re.search(r'lnL\(.*?np:\s*(\d+)\s*\):\s*([-+.0-9Ee]+)',text)
    if not m or 'check convergence' in text.lower() or not math.isfinite(float(m[2])):
        raise ValueError('Invalid likelihood or convergence warning: '+name)
    return int(m[1]),float(m[2])

def run_one(job):
    b,r,src,out=job
    g=r['Orthogroup']
    folder=out/b/g
    folder.mkdir(parents=True)
    for filename,text in prepare(src,r).items():
        (folder/filename).write_text(text)
    L=int(r['Codons'])
    records=[]
    for s in FOCAL:
        z=dict(dataset=b,OG=g,foreground=s,original_codons=L,trimmed_codons=L-2*((L+9)//10),
               original_BH=float(r['FDR_PSG_'+s]),status='ok',lnL_null='',lnL_alt='',P='',BH='',significant='')
        try:
            n,x=fit(folder,'bsA_null_'+s)
            a,y=fit(folder,'bsA_alt_'+s)
            z.update(lnL_null=x,lnL_alt=y)
            if a!=n+1 or y<x-0.001:
                raise ValueError('Check nested model fit')
            z['P']=math.erfc(math.sqrt(max(0,y-x)))
        except (OSError,ValueError,subprocess.TimeoutExpired) as e:
            z['status']=str(e)
        records.append(z)
    return records

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=ROOT)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--threads',type=int,default=12)
    ap.add_argument('--run',action='store_true')
    args=ap.parse_args()
    out=args.out or args.root/'codeml_trim10_v1'
    if out.exists() or out.is_symlink(): raise SystemExit('Choose a new --out directory')
    if not shutil.which('codeml'): raise SystemExit('Activate the environment containing codeml')
    jobs=[]
    excluded=[]
    for b,count in [('B4',3696),('B6',712)]:
        base=args.root/('03_codeml_'+b)
        with (base/'branch_site_results.tsv').open() as f:
            rows=[r for r in csv.DictReader(f,delimiter='\t') if r['Status']=='ok']
        if len(rows)!=count or len({r['Orthogroup'] for r in rows})!=count:
            raise ValueError('Unexpected cohort: '+b)
        for r in rows:
            g=r['Orthogroup']
            if not re.fullmatch('OG[0-9]+',g): raise ValueError(g)
            src=base/'work'/g
            try:
                files=prepare(src,r)
                if files['codon.phy'] is None:
                    excluded.append(dict(dataset=b,OG=g,codons=r['Codons'],reason='no codons after trimming'))
                    print('EXCLUDED',b,g,r['Codons'],'codons before trimming')
                    continue
                for s in FOCAL:
                    if not 0<=float(r['FDR_PSG_'+s])<=1: raise ValueError(s)
            except Exception as e:
                raise ValueError(f'{src}: {e}') from e
            jobs.append((b,r,src,out))
        print('PASS',b,count,'eligible',sum(j[0]==b for j in jobs))
    if not args.run:
        print('Preflight only. Add --run to launch',4*len(jobs),'fits.')
        return
    out.mkdir(parents=True)
    if excluded: save(out/'excluded.tsv',excluded)
    allrows=[]
    with ThreadPoolExecutor(args.threads) as pool:
        for i,pair in enumerate(pool.map(run_one,jobs),1):
            allrows.extend(pair)
            if i%100==0: print(i,'/',len(jobs))
    for b in ['B4','B6']:
        for s in FOCAL:
            group=[r for r in allrows if r['dataset']==b and r['foreground']==s]
            bh(group)
            print(b,s,'failed',sum(r['status']!='ok' for r in group),'significant',sum(r['significant']==1 for r in group))
    save(out/'all_tests.tsv',allrows)
    shared=set.intersection(*[{r['OG'] for r in allrows if r['dataset']==b and r['foreground']=='S_cotti' and r['original_BH']<.05} for b in ('B4','B6')])
    focus=[r for r in allrows if r['OG'] in shared and r['foreground']=='S_cotti']
    if focus: save(out/'shared_candidates.tsv',focus)
    print('Original shared:',len(shared),'retained in both:',sum(sum(r['significant']==1 for r in focus if r['OG']==g)==2 for g in shared))
    print(out)

if __name__=='__main__':
    main()
