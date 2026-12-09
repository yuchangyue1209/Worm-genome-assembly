#!/usr/bin/env python3
"""Uniform focal eggNOG annotations, separate from frozen releases and old results.

Default: preflight only. --run starts two sequential jobs in a NEW output folder.
Requires eggNOG-mapper 2.1.13 in the active environment. Standard-library Python.
No downloads, release edits, --override, or automatic reuse of partial outputs.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path('/work/cyu/Schistocephalus_comparative_genomics')
COUNTS = {'S_cotti': 9234, 'S_solidus': 9796}
COTTI_SHA256 = '07cf93ad5b6edf2c27e5d42745fe425cd9b6029af1810aaf63ab8ee2b0d1d371'
PARAMETERS = ['--itype', 'proteins', '-m', 'diamond', '--sensmode', 'sensitive',
              '--evalue', '1e-5', '--score', '60', '--pident', '20',
              '--query_cover', '20', '--subject_cover', '20', '--tax_scope', '33208',
              '--target_orthologs', 'all', '--go_evidence', 'non-electronic', '--md5']


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def md5(sequence):
    return hashlib.md5(sequence.encode('ascii')).hexdigest()


def stamp(path):
    s = path.stat()
    return [s.st_size, s.st_mtime_ns, s.st_ctime_ns, s.st_ino]


def proteins(path):
    result, removed, key, parts = {}, 0, None, []

    def add():
        nonlocal removed
        if key in result:
            raise ValueError(f'Duplicate protein ID: {path}: {key}')
        seq = ''.join(parts).upper()
        if seq.endswith('*'):
            seq = seq[:-1]
            removed += 1
        if not seq or not re.fullmatch('[A-Z]+', seq):
            raise ValueError(f'Empty sequence, internal stop or invalid character: {path}: {key}')
        result[key] = seq

    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if key is not None:
                    add()
                key, parts = line[1:].split()[0], []
            else:
                if key is None:
                    raise ValueError(f'Sequence before header: {path}')
                parts.append(line)
    if key is not None:
        add()
    return result, removed


def command(emapper, db, query, output, species, cpu):
    return [emapper, '-i', str(query), '--data_dir', str(db),
            '--dmnd_db', str(db / 'eggnog_proteins.dmnd'),
            '--output', species, '--output_dir', str(output),
            '--temp_dir', str(output / 'tmp'), '--cpu', str(cpu), *PARAMETERS]


def check_annotations(path, sequences):
    header, seen, counts = None, set(), dict(GO=0, KO=0, Pathway=0, Description=0)
    footer = False
    with path.open() as handle:
        for number, line in enumerate(handle, 1):
            line = line.rstrip('\r\n')
            if not line:
                continue
            if line.startswith('#query\t'):
                if header is not None:
                    raise ValueError(f'Duplicate header: {path}:{number}')
                header = line[1:].split('\t')
                if len(set(header)) != len(header) or not {'query', 'md5', 'GOs', 'KEGG_ko', 'KEGG_Pathway', 'Description'}.issubset(header):
                    raise ValueError(f'Invalid annotation header: {path}')
            elif line.startswith('#'):
                if line.startswith('## Total time (seconds):'):
                    footer = True
            else:
                fields = line.split('\t')
                if header is None or len(fields) != len(header):
                    raise ValueError(f'Annotation column mismatch: {path}:{number}')
                row = dict(zip(header, fields))
                key = row['query']
                if key not in sequences or key in seen:
                    raise ValueError(f'Unknown/duplicate query: {path}:{number}: {key}')
                if row['md5'].lower() != md5(sequences[key]):
                    raise ValueError(f'Annotation MD5 mismatch: {path}:{number}: {key}')
                seen.add(key)
                for label, field in [('GO', 'GOs'), ('KO', 'KEGG_ko'), ('Pathway', 'KEGG_Pathway'), ('Description', 'Description')]:
                    counts[label] += row[field] not in ('', '-')
    if header is None or not footer:
        raise ValueError(f'Missing header/completion footer: {path}')
    return seen, counts


def write_json(path, data):
    with path.open('x') as handle:
        json.dump(data, handle, indent=2)
        handle.write('\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, default=ROOT)
    p.add_argument('--db', type=Path, default=Path('/work/cyu/databases/eggnog_mapper'))
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--cpu', type=int, default=20)
    p.add_argument('--run', action='store_true')
    args = p.parse_args()
    args.root, args.db, args.out = [x.absolute() for x in (args.root, args.db, args.out)]
    if args.cpu < 1:
        raise ValueError('--cpu must be positive')
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(f'Output already exists; nothing overwritten: {args.out}')
    emapper, diamond = shutil.which('emapper.py'), shutil.which('diamond')
    if not emapper or not diamond:
        raise ValueError('Activate an environment containing emapper.py and diamond')
    version = subprocess.check_output([emapper, '--data_dir', str(args.db), '--version'], stderr=subprocess.STDOUT, text=True)
    if not re.search(r'emapper-2\.1\.13\b', version):
        raise ValueError(f'Expected eggNOG-mapper 2.1.13, got: {version.strip()}')
    diamond_version = subprocess.check_output([diamond, 'version'], stderr=subprocess.STDOUT, text=True)
    dbfiles = [args.db / name for name in ['eggnog.db', 'eggnog.taxa.db', 'eggnog_proteins.dmnd']]
    for path in dbfiles:
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f'Missing/empty database file: {path}')
    inp = args.root / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input'
    sequences, sources = {}, {}
    for sp, count in COUNTS.items():
        path = inp / (sp + '.faa')
        before = stamp(path)
        seqs, removed = proteins(path)
        digest = sha(path)
        if stamp(path) != before:
            raise ValueError(f'Input changed during preflight: {path}')
        if len(seqs) != count:
            raise ValueError(f'{sp}: expected {count} proteins, found {len(seqs)}')
        if sp == 'S_cotti' and digest != COTTI_SHA256:
            raise ValueError('S_cotti FASTA differs from the confirmed 9234-protein manuscript/release baseline')
        sequences[sp] = seqs
        sources[sp] = dict(path=str(path), sha256=digest, proteins=count,
                           terminal_stops_removed_in_derived_input=removed)
        print(f'PASS input: {sp}: {count} proteins; derived input removes {removed} terminal stops', flush=True)
    print(version.strip(), flush=True)
    if not args.run:
        for sp in COUNTS:
            print('PLANNED:', shlex.join(command(emapper, args.db, args.out / 'inputs' / (sp + '.faa'), args.out / sp, sp, args.cpu)))
        print('PREFLIGHT PASS. No jobs launched and no output directory created. Add --run to execute.')
        return
    args.out.mkdir(parents=True, exist_ok=False)
    try:
        db_state, db_hash = {}, {}
        for path in dbfiles:
            print('HASH database (may take several minutes):', path, flush=True)
            state = stamp(path)
            db_hash[str(path)] = sha(path)
            if stamp(path) != state:
                raise ValueError(f'Database changed while hashing: {path}')
            db_state[path] = state
        inputs = args.out / 'inputs'
        inputs.mkdir()
        commands = {}
        for sp, seqs in sequences.items():
            query = inputs / (sp + '.faa')
            with query.open('x') as handle:
                for key, seq in seqs.items():
                    handle.write(f'>{key}\n{seq}\n')
            sources[sp]['derived_input'] = str(query)
            sources[sp]['derived_sha256'] = sha(query)
            commands[sp] = command(emapper, args.db, query, args.out / sp, sp, args.cpu)
        manifest = dict(start_UTC=now(), input_provenance=sources, database_sha256=db_hash,
                        emapper_version=version.strip(), diamond_version=diamond_version.strip(),
                        emapper_executable=emapper, emapper_script_sha256=sha(Path(emapper)),
                        diamond_executable=diamond, diamond_sha256=sha(Path(diamond)),
                        runner_sha256=sha(Path(__file__)), conda_prefix=os.environ.get('CONDA_PREFIX'),
                        commands=commands, release_files_modified=False,
                        scope='New functional annotations only; existing structural annotation, OrthoFinder and CAFE inputs unchanged')
        write_json(args.out / 'run_manifest.json', manifest)
        summary = []
        for sp, seqs in sequences.items():
            for path, state in db_state.items():
                if stamp(path) != state:
                    raise ValueError(f'Database changed between jobs: {path}')
            out = args.out / sp
            (out / 'tmp').mkdir(parents=True)
            print(f'START: {sp} {now()}', flush=True)
            with (out / 'run.log').open('x') as log:
                subprocess.run(commands[sp], stdout=log, stderr=subprocess.STDOUT, check=True)
            annotations = out / (sp + '.emapper.annotations')
            seen, counts = check_annotations(annotations, seqs)
            if sha(inputs / (sp + '.faa')) != sources[sp]['derived_sha256']:
                raise ValueError(f'Derived input changed: {sp}')
            for path, state in db_state.items():
                if stamp(path) != state:
                    raise ValueError(f'Database changed during job: {path}')
            with (out / 'protein_annotation_status.tsv').open('x') as handle:
                writer = csv.writer(handle, delimiter='\t')
                writer.writerow(['Protein_ID', 'Length_aa', 'MD5', 'Status'])
                for key, seq in seqs.items():
                    writer.writerow([key, len(seq), md5(seq), 'ANNOTATION_ROW_MD5_VERIFIED' if key in seen else 'NO_ANNOTATION_ROW'])
            record = dict(Species=sp, Input_proteins=len(seqs), Annotated_rows=len(seen),
                          No_annotation_row=len(seqs) - len(seen), GO_proteins=counts['GO'],
                          KO_proteins=counts['KO'], Pathway_proteins=counts['Pathway'],
                          Description_proteins=counts['Description'])
            summary.append(record)
            write_json(out / 'COMPLETE.json', dict(finished_UTC=now(), summary=record, annotation_sha256=sha(annotations)))
            print(f'PASS: {sp}: {len(seen)} annotation rows with verified MD5', flush=True)
        with (args.out / 'summary.tsv').open('x') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(summary[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(summary)
        write_json(args.out / 'COMPLETE.json', dict(status='COMPLETE', finished_UTC=now(), summary=summary))
        print('COMPLETE:', args.out, flush=True)
    except (Exception, KeyboardInterrupt) as exc:
        write_json(args.out / 'FAILED.json', dict(time_UTC=now(), error=str(exc),
                                                note='Partial outputs preserved. Do not overwrite; inspect species run.log.'))
        raise


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f'STOPPED: {exc}')
