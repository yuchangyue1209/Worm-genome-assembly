"""Synthetic input verification; never touches real server outputs."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    base=root/'results/ncrna_v1'
    c=base/'05_ncrna_candidate_v1';c.mkdir(parents=True)
    (base/'02_rfam').mkdir()
    (base/'02_rfam/Scotti_nuclear.rfam.tblout').write_text('# Program: cmscan\n# Version: 1.1.5\n')
    rows=['##gff-version 3\n']
    for i in range(344):rows.append(f'chr\ttest\ttRNA\t{i+1}\t{i+1}\t.\t+\t.\tID=t{i};Name=tRNA-Ala\n')
    for i in range(3337):rows.append(f'chr\ttest\tsnRNA\t{i+400}\t{i+400}\t.\t+\t.\tID=r{i};Name=U1\n')
    gff=c/'Scotti_nuclear.ncRNA.combined.candidate.gff3'
    gff.write_text(''.join(rows));original=gff.read_bytes()
    (c/'summary.json').write_text(json.dumps(dict(combined_candidate_features=3681,Rfam_core_candidate_features=3337,Rfam_core_families={'U1':3337})))
    out=root/'evidence'
    cmd=[sys.executable,str(Path(__file__).with_name('collect_scotti_ncrna_methods.py')),'--root',str(root),'--db',str(root/'absent_db'),'--out',str(out)]
    subprocess.run(cmd,check=True,stdout=subprocess.PIPE)
    result=json.loads((out/'methods_evidence.json').read_text())
    assert result['composition']=={'snRNA':3337,'tRNA':344}
    assert result['Infernal_versions_from_original_tblout']==['1.1.5']
    assert result['Rfam_release'].startswith('not_assigned')
    repeated=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    assert repeated.returncode!=0
    assert gff.read_bytes()==original
print('PASS: synthetic baseline counts, family agreement, original-table version metadata, no invented Rfam release, overwrite/source protection.')
