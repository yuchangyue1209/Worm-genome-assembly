#!/usr/bin/env python3
"""Annotate final Scotti all-isoform proteins without changing frozen releases.

Default: read-only preflight. --run creates a NEW output directory.
Requires the completed focal-uniform run as parameter/database provenance.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
from datetime import datetime, timezone

ROOT = Path('/work/cyu/Schistocephalus_comparative_genomics')
RELEASE = Path('/work/shared/Scotti_release_v1.0_preNCBI_20261118')
PARAMETERS = ['--itype', 'proteins', '-m', 'diamond', '--sensmode', 'sensitive',
              '--evalue', '1e-5', '--score', '60', '--pident', '20',
              '--query_cover', '20', '--subject_cover', '20', '--tax_scope', '33208',
              '--target_orthologs', 'all', '--go_evidence', 'non-electronic', '--md5']
PRIMARY_SHA = '07cf93ad5b6edf2c27e5d42745fe425cd9b6029af1810aaf63ab8ee2b0d1d371'
PREFIX = 'S_cotti_all_isoforms'


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def stamp(path):
    s = path.stat()
    return (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)


def write_json(path, data):
    with path.open('x') as handle:
        json.dump(data, handle, indent=2)
        handle.write('\n')


def proteins(path, expected):
    seqs, removed, key, parts = {}, 0, None, []

    def add():
        nonlocal removed
        if key in seqs:
            raise ValueError(f'Duplicate protein ID: {key}')
        sequence = ''.join(parts).upper()
        if sequence.endswith('*'):
            sequence = sequence[:-1]
            removed += 1
        if not sequence or not re.fullmatch('[A-Z]+', sequence):
            raise ValueError(f'Empty sequence, internal stop or invalid character: {key}')
        seqs[key] = sequence

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                if key is not None:
                    add()
                if not line[1:].split():
                    raise ValueError('Empty FASTA header')
                key, parts = line[1:].split()[0], []
            else:
                if key is None:
                    raise ValueError('Sequence before FASTA header')
                parts.append(line)
    if key is not None:
        add()
    if len(seqs) != expected:
        raise ValueError(f'{path}: expected {expected} proteins, found {len(seqs)}')
    return seqs, removed


def check_recorded_command(command):
    if not isinstance(command, list):
        raise ValueError('Expected a recorded argv list in focal run manifest')
    for flag, value in zip(PARAMETERS[:-1:2], PARAMETERS[1:-1:2]):
        if command.count(flag) != 1 or command[command.index(flag) + 1] != value:
            raise ValueError(f'Focal run parameter mismatch: {flag} {value}')
    if '--md5' not in command:
        raise ValueError('Focal run did not record --md5')


def check_annotations(path, sequences):
    header, seen, footer = None, set(), False
    counts = dict(GO=0, KO=0, Pathway=0, Description=0)
    with path.open() as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.rstrip('\r\n')
            if not line:
                continue
            if line.startswith('#query\t'):
                if header is not None:
                    raise ValueError('Duplicate annotation header')
                header = line[1:].split('\t')
                required = {'query', 'md5', 'GOs', 'KEGG_ko', 'KEGG_Pathway', 'Description'}
                if len(set(header)) != len(header) or not required.issubset(header):
                    raise ValueError('Invalid annotation header')
            elif line.startswith('#'):
                footer |= line.startswith('## Total time (seconds):')
            else:
                fields = line.split('\t')
                if header is None or len(fields) != len(header):
                    raise ValueError(f'Annotation column mismatch at line {number}')
                row = dict(zip(header, fields))
                key = row['query']
                if key not in sequences or key in seen:
                    raise ValueError(f'Unknown/duplicate annotated protein: {key}')
                if row['md5'].lower() != hashlib.md5(sequences[key].encode('ascii')).hexdigest():
                    raise ValueError(f'Annotation sequence MD5 mismatch: {key}')
                seen.add(key)
                for label, field in [('GO', 'GOs'), ('KO', 'KEGG_ko'),
                                     ('Pathway', 'KEGG_Pathway'), ('Description', 'Description')]:
                    counts[label] += row[field] not in ('', '-')
    if header is None or not footer:
        raise ValueError('Missing annotation header/completion footer')
    return seen, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release', type=Path, default=RELEASE)
    parser.add_argument('--db', type=Path, default=Path('/work/cyu/databases/eggnog_mapper'))
    parser.add_argument('--focal-run', type=Path,
                        default=ROOT / '05_functional_annotation/eggnog_focal_uniform_v1')
    parser.add_argument('--out', type=Path,
                        default=ROOT / '05_functional_annotation/eggnog_scotti_alliso_uniform_v1')
    parser.add_argument('--cpu', type=int, default=20)
    parser.add_argument('--run', action='store_true')
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(f'Output already exists; nothing overwritten: {args.out}')
    args.release, args.db, args.focal_run, args.out = [
        p.resolve() for p in (args.release, args.db, args.focal_run, args.out)]
    if args.cpu < 1:
        raise ValueError('--cpu must be positive')
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(f'Output already exists; nothing overwritten: {args.out}')
    for protected in (args.release, args.db, args.focal_run):
        if args.out == protected or protected in args.out.parents:
            raise ValueError(f'Output may not be inside protected source: {protected}')

    manifest_path = args.focal_run / 'run_manifest.json'
    with manifest_path.open() as handle:
        old = json.load(handle)
    if not re.search(r'emapper-2\.1\.13\b', old['emapper_version']):
        raise ValueError('Focal manifest does not record eggNOG-mapper 2.1.13')
    with (args.focal_run / 'COMPLETE.json').open() as handle:
        if json.load(handle).get('status') != 'COMPLETE':
            raise ValueError('Focal uniform run is not marked COMPLETE')
    for species, expected in [('S_cotti', 9234), ('S_solidus', 9796)]:
        if old['input_provenance'][species]['proteins'] != expected:
            raise ValueError(f'Unexpected manuscript baseline: {species}')
        check_recorded_command(old['commands'][species])
    print('PASS: parameters match both completed focal-species commands', flush=True)

    sources = [args.release / 'proteins/Scotti_proteins.all_isoforms.v1.0.fa',
               args.release / 'proteins/Scotti_proteins.longest_isoform.v1.0.fa']
    states = {p: stamp(p) for p in sources}
    sequences, removed = proteins(sources[0], 11464)
    primary, _ = proteins(sources[1], 9234)
    hashes = {str(p): sha(p) for p in sources}
    if hashes[str(sources[1])] != PRIMARY_SHA:
        raise ValueError('Release representatives differ from confirmed manuscript baseline')
    if any(sequences.get(k) != v for k, v in primary.items()):
        raise ValueError('Representative proteins are not an exact sequence subset of all isoforms')
    if any(stamp(p) != states[p] for p in sources):
        raise ValueError('Release input changed during preflight')
    print(f'PASS input: 11464 isoforms; 9234 matching representatives; '
          f'{removed} terminal stops removed only in derived input', flush=True)

    emapper, diamond = shutil.which('emapper.py'), shutil.which('diamond')
    if not emapper or not diamond:
        raise ValueError('Activate an environment containing emapper.py and diamond')
    version = subprocess.check_output([emapper, '--data_dir', str(args.db), '--version'],
                                      stderr=subprocess.STDOUT, text=True).strip()
    if not re.search(r'emapper-2\.1\.13\b', version):
        raise ValueError(f'Expected eggNOG-mapper 2.1.13: {version}')
    diamond_version = subprocess.check_output([diamond, 'version'], text=True).strip()
    if diamond_version != old['diamond_version'].strip():
        raise ValueError('DIAMOND version differs from the completed focal uniform run')
    dbfiles = [args.db / name for name in ['eggnog.db', 'eggnog.taxa.db', 'eggnog_proteins.dmnd']]
    for path in dbfiles:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f'Missing/empty database: {path}')
    query = args.out / 'inputs/S_cotti_all_isoforms.no_terminal_stop.faa'
    result_dir = args.out / 'S_cotti'
    command = [emapper, '-i', str(query), '--data_dir', str(args.db),
               '--dmnd_db', str(args.db / 'eggnog_proteins.dmnd'),
               '--output', PREFIX, '--output_dir', str(result_dir),
               '--temp_dir', str(result_dir / 'tmp'), '--cpu', str(args.cpu), *PARAMETERS]
    print(version, flush=True)
    print('COMMAND:', shlex.join(command), flush=True)
    if not args.run:
        print('PREFLIGHT PASS. No files written/jobs launched. Add --run to execute; '
              'database checksums will be compared before launch.')
        return

    args.out.mkdir(parents=True, exist_ok=False)
    try:
        dbhash, dbstate = {}, {}
        for path in dbfiles:
            print('HASH database (may take several minutes):', path, flush=True)
            dbstate[path] = stamp(path)
            digest = sha(path)
            expected = [v for k, v in old['database_sha256'].items() if Path(k).name == path.name]
            if len(expected) != 1 or digest != expected[0]:
                raise ValueError(f'Database differs from manuscript uniform run: {path}')
            if stamp(path) != dbstate[path]:
                raise ValueError(f'Database changed while hashing: {path}')
            dbhash[str(path)] = digest
        print('PASS: all three database checksums match the focal uniform run', flush=True)
        query.parent.mkdir()
        with query.open('x') as handle:
            for key, seq in sequences.items():
                handle.write(f'>{key}\n{seq}\n')
        query_sha = sha(query)
        (result_dir / 'tmp').mkdir(parents=True)
        provenance = dict(start_UTC=now(), release_input_sha256=hashes,
                          derived_input=str(query), derived_input_sha256=query_sha,
                          input_proteins=11464, representative_proteins=9234,
                          terminal_stops_removed_in_derived_input=removed,
                          focal_manifest=str(manifest_path), focal_manifest_sha256=sha(manifest_path),
                          database_sha256=dbhash, emapper_version=version,
                          diamond_version=diamond_version, command=command,
                          runner_sha256=sha(Path(__file__)), conda_prefix=os.environ.get('CONDA_PREFIX'),
                          release_files_modified=False,
                          scope='New eggNOG annotation only; no evidence/GFF/release integration performed')
        write_json(args.out / 'run_manifest.json', provenance)
        print('START: S_cotti all isoforms', now(), flush=True)
        with (result_dir / 'run.log').open('x') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        annotations = result_dir / (PREFIX + '.emapper.annotations')
        seen, counts = check_annotations(annotations, sequences)
        if sha(query) != query_sha:
            raise ValueError('Derived input changed during run')
        if any(stamp(p) != s for p, s in {**states, **dbstate}.items()):
            raise ValueError('Source/database changed during run')
        with (args.out / 'protein_annotation_status.tsv').open('x') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['Protein_ID', 'Length_aa', 'MD5', 'Is_representative', 'Status'])
            for key, seq in sequences.items():
                writer.writerow([key, len(seq), hashlib.md5(seq.encode('ascii')).hexdigest(),
                                 key in primary, 'ANNOTATION_ROW_MD5_VERIFIED' if key in seen else 'NO_ANNOTATION_ROW'])
        summary = dict(Input_proteins=11464, Annotated_rows=len(seen),
                       No_annotation_row=11464-len(seen),
                       Representative_annotation_rows=len(seen.intersection(primary)), **counts)
        write_json(args.out / 'COMPLETE.json', dict(status='COMPLETE', finished_UTC=now(),
                   summary=summary, annotation_sha256=sha(annotations), release_files_modified=False))
        print('PASS:', json.dumps(summary), flush=True)
        print('COMPLETE:', args.out, flush=True)
        print('NOTE: new results are not yet integrated into or published with the frozen release.')
    except (Exception, KeyboardInterrupt) as exc:
        write_json(args.out / 'FAILED.json', dict(time_UTC=now(), error=str(exc),
                   note='Partial outputs preserved; no overwrite/resume. Inspect S_cotti/run.log.'))
        raise


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f'STOPPED: {exc}')
