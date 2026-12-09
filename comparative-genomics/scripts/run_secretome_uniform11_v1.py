#!/usr/bin/env python3
"""Uniform eleven-species secretome pipeline; stage safely, promote explicitly.

Default is read-only preflight. --run creates a NEW output directory.
Historical SignalP mode/checkpoint identity is not established by this run.
"""
import argparse
import csv
import io
import hashlib
import importlib.util
import json
import os
import math
import re
import uuid
from pathlib import Path
import shlex
import subprocess
import sys
from datetime import datetime, timezone

sys.dont_write_bytecode = True
helper_path = Path(__file__).with_name('05c_eggnog_scotti_alliso_uniform_v1.py')
spec = importlib.util.spec_from_file_location('secretome_input_helpers', helper_path)
helper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(helper)
ROOT = Path('/work/cyu/Schistocephalus_comparative_genomics')
COUNTS = {'S_solidus': 9796, 'S_cotti': 9234, 'L_intestinalis': 27256,
          'D_latus': 19930, 'Spirometra_Aus1': 11064, 'S_proliferum': 28993,
          'E_multilocularis': 10656, 'H_microstoma': 10139, 'E_granulosus': 9985,
          'T_solium': 11854, 'T_multiceps': 12502}


def tsv(path, header, rows):
    with path.open('x') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def input_paths(root, species, cotti_primary):
    baseline = root / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input' / f'{species}.faa'
    standardized = root / '02_standardized_data/proteins_primary' / f'{species}.faa'
    if not baseline.is_file():
        raise FileNotFoundError(f'Frozen eleven-species OrthoFinder input missing: {baseline}')
    if species == 'S_cotti':
        # The selected release is authoritative; never recreate/replace a standardization link.
        source = cotti_primary if cotti_primary.is_file() else baseline
    else:
        source = standardized if standardized.is_file() else baseline
    if source == baseline:
        print(f'NOTE: using frozen manuscript input directly for {species}: {source}', flush=True)
    return source, baseline


def merops_metadata(path):
    # Legacy MEROPS descriptions may contain Windows-1252 punctuation.
    # Decode descriptions losslessly; never rewrite the FASTA or relax protein bytes.
    raw = path.read_bytes()
    try:
        text, encoding = raw.decode('utf-8'), 'utf-8'
    except UnicodeDecodeError:
        try:
            text, encoding = raw.decode('cp1252'), 'windows-1252'
        except UnicodeDecodeError as exc:
            raise ValueError(f'MEROPS metadata encoding is neither UTF-8 nor Windows-1252: {path}') from exc
        print(f'NOTE: MEROPS metadata decoded as {encoding}; original file unchanged: {path}', flush=True)
    pattern = re.compile(r'^>\s*(MER\d+)\s+-\s+(.*?)\s+\[([^\]]+)\]#([^#]+)#')
    result, current, length = {}, None, 0
    ignored_internal_whitespace = 0
    whitespace = ' \t\r\n\v\f'
    whitespace_table = str.maketrans('', '', whitespace)
    def save():
        if current is not None:
            accession, name, identifier, family = current
            if accession in result or length == 0:
                raise ValueError(f'Duplicate/empty MEROPS sequence: {accession}')
            result[accession] = (name, identifier, family.strip(), length)
    with io.StringIO(text) as handle:
        for raw in handle:
            if raw.startswith('>'):
                save()
                match = pattern.match(raw.rstrip())
                if not match:
                    raise ValueError(f'Unrecognized MEROPS metadata header: {raw[:160]}')
                current, length = match.groups(), 0
                if not current[0].isascii() or not current[2].isascii() or not current[3].isascii():
                    raise ValueError('MEROPS accession/identifier/family must remain ASCII')
            else:
                sequence_line = raw.strip(whitespace)
                normalized = sequence_line.translate(whitespace_table)
                ignored_internal_whitespace += len(sequence_line) - len(normalized)
                sequence_line = normalized
                if sequence_line and (not sequence_line.isascii() or not re.fullmatch('[A-Za-z*]+', sequence_line)):
                    raise ValueError(f'Non-ASCII or invalid MEROPS sequence near {current[0] if current else "start"}')
                length += len(sequence_line)
    save()
    if not result:
        raise ValueError('No MEROPS reference records')
    if ignored_internal_whitespace:
        print(f'NOTE: ignored {ignored_internal_whitespace} internal ASCII whitespace characters '
              f'when counting MEROPS reference residues; source file unchanged', flush=True)
    return result


def topology_record(record, sequence):
    topology = record.get('topology_string')
    protein_type = str(record.get('type', '')).strip()
    segments = record.get('segments')
    if not protein_type or protein_type.upper() == 'UNKNOWN' or not isinstance(topology, str):
        raise ValueError('Missing DeepTMHMM2 type/topology_string')
    if len(topology) != len(sequence) or not isinstance(segments, list) or not segments:
        raise ValueError('Missing/incomplete topology segments')
    pos, tm_starts, signal = 1, [], False
    for segment in segments:
        if isinstance(segment, dict):
            label = segment.get('name') or segment.get('type') or segment.get('label')
            start, end = segment.get('start'), segment.get('end')
        elif isinstance(segment, (tuple, list)) and len(segment) == 3:
            label, start, end = segment
        else:
            raise ValueError('Unrecognized topology segment schema')
        if not label or not isinstance(start, int) or not isinstance(end, int):
            raise ValueError('Invalid topology segment label/coordinates')
        if start != pos or end < start or end > len(sequence):
            raise ValueError('Segments must be contiguous, 1-based inclusive and cover the sequence')
        name = re.sub('[^a-z]', '', str(label).lower())
        region = topology[start-1:end]
        if name in ('tmhelix', 'transmembrane', 'transmembranehelix'):
            if set(region) != {'M'}:
                raise ValueError('TMhelix segment/topology disagreement')
            tm_starts.append(start)
        elif name in ('signal', 'signalpeptide'):
            if set(region) != {'S'}:
                raise ValueError('Signal segment/topology disagreement')
            signal = True
        elif name in ('betasheet', 'betastrand'):
            if set(region) != {'B'}:
                raise ValueError('Beta segment/topology disagreement')
        elif any(letter in region for letter in 'MSB'):
            raise ValueError(f'Unrecognized label on a membrane/signal segment: {label}')
        pos = end + 1
    if pos != len(sequence) + 1:
        raise ValueError('Topology segments do not cover entire sequence')
    beta = ('beta' in protein_type.lower() and 'barrel' in protein_type.lower()) or 'B' in topology
    return protein_type, signal, tm_starts, beta


def best_merops(path, candidates, metadata):
    best = {}
    with path.open() as handle:
        for number, row in enumerate(csv.reader(handle, delimiter='\t'), 1):
            if not row:
                continue
            if len(row) != 14:
                raise ValueError(f'MEROPS BLAST column mismatch: {path}:{number}')
            query, subject = row[:2]
            if query not in candidates or subject not in metadata:
                raise ValueError(f'Unexpected MEROPS query/subject: {query}, {subject}')
            identity, length, evalue, score = float(row[2]), int(row[3]), float(row[10]), float(row[11])
            qlen, slen = int(row[12]), int(row[13])
            if qlen != len(candidates[query]) or slen != metadata[subject][3]:
                raise ValueError('MEROPS BLAST lengths disagree with query/reference FASTA')
            if length < 1 or slen < 1 or not all(math.isfinite(x) for x in [identity, evalue, score]):
                raise ValueError('Invalid numeric BLAST fields')
            coverage = 100.0 * length / slen  # Legacy project definition: alignment length / subject length.
            if evalue > 1e-5 or coverage < 50:
                continue
            rank = (score, -evalue, coverage, identity)
            hit = dict(subject=subject, identity=identity, length=length,
                       evalue=evalue, score=score, coverage=coverage, rank=rank)
            previous = best.get(query)
            if previous is None or rank > previous['rank'] or (rank == previous['rank'] and subject < previous['subject']):
                best[query] = hit
    return best


def integrate_and_merops(a, sequences, env, metadata):
    integrated = a.out / 'integrated_final'
    merops = a.out / 'merops'
    integrated.mkdir()
    (merops / 'raw_classical_secretome').mkdir(parents=True)
    (merops / 'logs_classical_secretome').mkdir()
    summaries, annotations, merops_counts = [], [], []
    completed = {}
    for species, seqs in sequences.items():
        signalp = {}
        with (a.out / 'signalp6' / species / 'prediction_results.txt').open() as handle:
            for row in csv.reader(handle, delimiter='\t'):
                if row and not row[0].startswith('#'):
                    key = row[0].split()[0]
                    if key in signalp or key not in seqs or row[1] not in ('SP', 'OTHER', 'SP(Sec/SPI)'):
                        raise ValueError(f'Unexpected eukaryotic SignalP record: {row[:2]}')
                    signalp[key] = row[1]
        data = json.loads((a.out / 'deeptmhmm2' / species / 'predictions.json').read_text())
        records = data.get('predictions', []) if isinstance(data, dict) else data
        topology = {}
        for record in records:
            if not isinstance(record, dict) or not record.get('id'):
                continue
            key = str(record['id']).split()[0]
            if key in topology or key not in seqs:
                raise ValueError(f'Unexpected/duplicate topology ID: {key}')
            topology[key] = topology_record(record, seqs[key])
        if set(topology) != set(seqs) or set(signalp) != {k for k, s in seqs.items() if len(s) >= 10}:
            raise ValueError(f'Prediction coverage mismatch: {species}')
        master, classical, sp_count, post_count, beta_count = [], {}, 0, 0, 0
        for key, seq in seqs.items():
            prediction = signalp.get(key, 'NOT_EVALUATED_LT10AA')
            ptype, has_signal, starts, beta = topology[key]
            positive = prediction.startswith('SP')
            post_tm = any(start > 40 for start in starts)
            is_classical = positive and not post_tm and not beta
            sp_count += positive
            post_count += positive and post_tm
            beta_count += positive and beta
            if is_classical:
                classical[key] = seq
            master.append([key, prediction, ptype, int(has_signal), ','.join(map(str, starts)),
                           int(post_tm), int(beta), int(is_classical)])
        tsv(integrated / f'{species}.secretome_master.tsv',
            ['Protein_ID', 'SignalP_prediction', 'DeepTMHMM2_type', 'DeepTMHMM2_signal',
             'TM_starts', 'TM_start_gt40', 'Beta_barrel', 'Classical_secretome'], master)
        fasta = integrated / f'{species}.classical_secretome.faa'
        with fasta.open('x') as handle:
            for key, seq in classical.items():
                handle.write(f'>{key}\n{seq}\n')
        with (integrated / f'{species}.classical_secretome.ids').open('x') as handle:
            handle.write(''.join(k + '\n' for k in classical))
        summaries.append([species, len(seqs), len(signalp), sp_count, len(classical), post_count, beta_count, 0,
                          len(seqs)-len(signalp)])
        raw = merops / 'raw_classical_secretome' / f'{species}.merops.blastp.tsv'
        command = [str(a.blastp), '-query', str(fasta), '-db', str(a.merops_db), '-evalue', '1e-5',
                   '-max_target_seqs', '50', '-seg', 'yes', '-num_threads', str(a.cpu),
                   '-outfmt', '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen',
                   '-out', str(raw)]
        helper.write_json(merops / f'{species}.command.json', dict(command=command, candidates=len(classical)))
        print('START MEROPS:', species, len(classical), now(), flush=True)
        with (merops / 'logs_classical_secretome' / f'{species}.log').open('x') as log:
            if classical:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True, env=env)
            else:
                log.write('No classical-secretome candidates; BLAST not launched.\n')
                raw.touch(exist_ok=False)
        hits = best_merops(raw, classical, metadata)
        counts = {'Protease': 0, 'Protease_inhibitor': 0, 'Unclassified': 0}
        for key in sorted(hits):
            hit = hits[key]
            name, identifier, family, _ = metadata[hit['subject']]
            category = ('Protease_inhibitor' if family.upper().startswith('I') else
                        'Protease' if re.match(r'^[A-Z]\d', family.upper()) else 'Unclassified')
            counts[category] += 1
            annotations.append([species, key, hit['subject'], name, identifier, family, category,
                                hit['identity'], hit['length'], hit['evalue'], hit['score'], hit['coverage']])
        merops_counts.append([species, counts['Protease'], counts['Protease_inhibitor'],
                              counts['Protease']+counts['Protease_inhibitor'], counts['Unclassified'], len(hits)])
        completed[species] = dict(primary=len(seqs), classical=len(classical), MEROPS=counts)
        print('PASS integrated/MEROPS:', species, completed[species], flush=True)
    tsv(integrated / 'secretome_summary.tsv',
        ['Species', 'Primary_proteins', 'SignalP_records', 'SignalP_SP', 'Classical_secretome',
         'SP_with_TM_start_gt40', 'SP_beta_barrel', 'Missing_DeepTMHMM2', 'SignalP_excluded_lt10aa'], summaries)
    tsv(merops / 'merops_confirmed_secretome_annotations_all_species.tsv',
        ['Species', 'Protein_ID', 'MEROPS_accession', 'MEROPS_name', 'MEROPS_ID', 'MEROPS_family',
         'MEROPS_class', 'Percent_identity', 'Alignment_length', 'Evalue', 'Bitscore', 'Subject_coverage'], annotations)
    tsv(merops / 'merops_confirmed_secretome_summary_all_species.tsv',
        ['Species', 'Protease', 'Protease_inhibitor', 'Classified_total', 'Unclassified', 'All_MEROPS_hits'], merops_counts)
    (a.out / 'README.txt').write_text(
        'Uniform11 new predictions and homology annotations. Selected protein input sets.\n'
        'E_multilocularis includes 1,464 CDS proteins without gene Parent; not a verified one-per-gene set.\n'
        'Classified_total excludes Unclassified; All_MEROPS_hits includes all unique retained queries.\n'
        'Classical candidates: SignalP-positive, no beta barrel, no TMhelix starting after residue 40.\n'
        'MEROPS: E<=1e-5, alignment length / subject length >=50%; best bitscore, Evalue, coverage, identity.\n'
        'Protease/inhibitor labels are homology predictions, not experimentally confirmed activity.\n'
        'The word confirmed in legacy-compatible filenames does not mean experimental validation.\n'
        'Unknown MEROPS family codes are retained as Unclassified, not silently counted as proteases.\n'
        'All old results remain unchanged until explicit promotion.\n')
    return completed


def promote(root, stage):
    """Recoverable directory replacement; never delete either collection."""
    root = root.resolve()
    old = root / '06_secretome'
    # Refuse symlink targets before resolution to avoid relocating another tree.
    if old.is_symlink() or stage.is_symlink():
        raise ValueError('Promotion refuses symlink directories')
    stage = stage.resolve()
    if not old.is_dir() or stage.parent != old or not stage.name.startswith('_uniform11_run'):
        raise ValueError('Promotion requires a completed _uniform11_run* child of the exact 06_secretome directory')
    complete = json.loads((stage / 'COMPLETE.json').read_text())
    if complete.get('status') != 'UNIFORM11_COMPLETE' or set(complete.get('summary', {})) != set(COUNTS):
        raise ValueError('Not a completed eleven-species run; old directory preserved')
    for species, count in COUNTS.items():
        if complete['summary'][species].get('primary') != count:
            raise ValueError(f'Completed input count mismatch: {species}')
    expected = complete.get('output_sha256', {})
    if not expected:
        raise ValueError('No completed output checksums')
    for relative, digest in expected.items():
        path = (stage / relative).resolve()
        if stage not in path.parents or not path.is_file() or helper.sha(path) != digest:
            raise ValueError(f'Completed output changed: {relative}')
    process_lines = subprocess.check_output(['ps', '-eo', 'pid=,args='], text=True).splitlines()
    for line in process_lines:
        match = re.match(r'\s*(\d+)\s+(.*)', line)
        if match and int(match[1]) != os.getpid() and str(old) in match[2]:
            if re.search(r'\b(signalp6|dtm2|blastp|09_integrate_secretome|10_merops)\b', match[2]):
                raise ValueError(f'Existing analysis still refers to old directory (PID {match[1]}); stop/review it before promotion')
    suffix = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + uuid.uuid4().hex[:8]
    archive = root / ('06_secretome.archive_before_uniform11_' + suffix)
    ready = root / ('06_secretome.uniform11_ready_' + suffix)
    if archive.exists() or ready.exists():
        raise FileExistsError('Archive/staging collision')
    stage.rename(ready)
    try:
        old.rename(archive)
    except BaseException:
        ready.rename(stage)
        raise
    try:
        ready.rename(old)
    except BaseException:
        archive.rename(old)
        ready.rename(stage)
        raise
    helper.write_json(old / 'PROMOTION.json', dict(time_UTC=now(), new_active_directory=str(old),
                       historical_stage_prefix=str(stage), archived_previous_directory=str(archive),
                       note='Historical absolute stage paths in manifests map to new_active_directory; no files deleted'))
    print('ACTIVE NEW RESULTS:', old, flush=True)
    print('RECOVERABLE OLD RESULTS:', archive, flush=True)


def now():
    return datetime.now(timezone.utc).isoformat()


def check_signalp(path, eligible):
    seen = set()
    with path.open() as handle:
        for row in csv.reader(handle, delimiter='\t'):
            if not row or row[0].startswith('#'):
                continue
            key = row[0].split()[0]
            if len(row) < 2 or key in seen or key not in eligible:
                raise ValueError(f'Invalid/duplicate/unexpected SignalP record: {key}')
            seen.add(key)
    if seen != set(eligible):
        raise ValueError(f'SignalP coverage incomplete: {len(seen)} / {len(eligible)}')
    return len(seen)


def check_three_line(path, sequences):
    seen = set()
    with path.open() as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence, topology = handle.readline().strip(), handle.readline().strip()
            if not header.startswith('>') or not topology:
                raise ValueError('Invalid/truncated DeepTMHMM2 three-line record')
            key = header[1:].split()[0]
            if key in seen or sequences.get(key) != sequence.upper() or len(topology) != len(sequence):
                raise ValueError(f'DeepTMHMM2 ID/sequence/topology mismatch: {key}')
            seen.add(key)
    if seen != set(sequences):
        raise ValueError(f'DeepTMHMM2 coverage incomplete: {len(seen)} / {len(sequences)}')
    return len(seen)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, default=ROOT)
    p.add_argument('--out', type=Path, default=ROOT / '06_secretome/_uniform11_run_v1')
    p.add_argument('--signalp', type=Path, default=Path('/home/cyu/.conda/envs/signalp6/bin/signalp6'))
    p.add_argument('--deeptm', type=Path, default=Path('/home/cyu/.conda/envs/deeptmhmm2/bin/dtm2'))
    p.add_argument('--model-dir', type=Path, default=Path('/home/cyu/.cache/deeptmhmm2'))
    p.add_argument('--signalp-mode', default='fast', choices=['fast', 'slow-sequential'])
    p.add_argument('--device', choices=['cpu', 'cuda'], default='cpu')
    p.add_argument('--batch-size', type=int, default=4)
    p.add_argument('--cpu', type=int, default=20)
    p.add_argument('--blastp', type=Path,
                   default=Path('/home/cyu/.conda/envs/genome_assembly/bin/blastp'))
    p.add_argument('--merops-db', type=Path,
                   default=Path('/work/cyu/databases/merops_12.4/merops_pepunit'))
    p.add_argument('--merops-fasta', type=Path,
                   default=Path('/work/cyu/databases/merops_12.4/pepunit.lib'))
    p.add_argument('--cotti-primary', type=Path,
                   default=Path('/work/shared/Scotti_release_v1.0_preNCBI_20261118/'
                                'proteins/Scotti_proteins.longest_isoform.v1.0.fa'))
    p.add_argument('--run', action='store_true')
    p.add_argument('--promote', action='store_true',
                   help='After a successful run, archive old 06_secretome and install the completed run at that path.')
    a = p.parse_args()
    if a.promote:
        if a.run:
            raise ValueError('--promote is a separate post-validation operation; do not combine with --run')
        promote(a.root, a.out)
        return
    if a.out.exists() or a.out.is_symlink():
        raise FileExistsError(f'Output exists; nothing overwritten: {a.out}')
    if a.batch_size < 1 or a.cpu < 1:
        raise ValueError('Batch size and CPU count must be positive')
    a.root, a.out = a.root.resolve(), a.out.resolve()
    if not (a.root / '06_secretome').resolve() in a.out.parents:
        raise ValueError('New output must be under this project 06_secretome directory')
    for protected in ['integrated', 'integrated_final', 'integrated_9species',
                      'signalp6', 'deeptmhmm2', 'merops', 'logs']:
        folder = (a.root / '06_secretome' / protected).resolve()
        if a.out == folder or folder in a.out.parents:
            raise ValueError('Refusing to write into a historical output directory')

    if not a.blastp.is_file() or not os.access(a.blastp, os.X_OK):
        raise ValueError(f'Missing BLASTP executable: {a.blastp}')
    print('CHECK: BLASTP version', flush=True)
    blast_version = subprocess.check_output([str(a.blastp), '-version'], text=True,
                                             encoding='utf-8', errors='backslashreplace').strip()
    print('CHECK: MEROPS metadata:', a.merops_fasta, flush=True)
    merops_meta = merops_metadata(a.merops_fasta)
    database_files = sorted(p for p in a.merops_db.parent.glob(a.merops_db.name + '.*')
                            if p.is_file() and p.suffix in {'.pin', '.psq', '.phr', '.pal', '.pdb',
                                                          '.pog', '.pot', '.ptf', '.pto', '.pjs'})
    if not any(p.suffix == '.pin' for p in database_files) or not any(p.suffix == '.psq' for p in database_files):
        raise ValueError(f'Missing MEROPS BLAST index files for {a.merops_db}')

    sources, sequences = {}, {}
    resources = [a.merops_fasta, *database_files, a.blastp, a.signalp, a.deeptm]
    states = {p: helper.stamp(p) for p in resources}
    for species, count in COUNTS.items():
        source, baseline = input_paths(a.root, species, a.cotti_primary)
        states[source], states[baseline] = helper.stamp(source), helper.stamp(baseline)
        print('CHECK: protein FASTA:', source, flush=True)
        try:
            seqs, stops = helper.proteins(source, count)
        except UnicodeDecodeError as exc:
            raise ValueError(f'Non-UTF-8 protein FASTA text: {source}; input not modified') from exc
        try:
            base, _ = helper.proteins(baseline, count)
        except UnicodeDecodeError as exc:
            raise ValueError(f'Non-UTF-8 baseline FASTA text: {baseline}; input not modified') from exc
        if seqs != base:
            raise ValueError(f'{species}: standardized input differs from frozen OrthoFinder sequences')
        if species == 'S_cotti' and helper.sha(baseline) != helper.PRIMARY_SHA:
            raise ValueError('S_cotti baseline SHA256 differs from confirmed release')
        sequences[species] = seqs
        sources[species] = dict(path=str(source), sha256=helper.sha(source),
                                baseline=str(baseline), baseline_sha256=helper.sha(baseline),
                                proteins=count, terminal_stops_removed=stops,
                                SignalP_excluded_lt10aa=sum(len(s) < 10 for s in seqs.values()))
        print('PASS input:', species, sources[species], flush=True)

    help_text, packages = {}, {}
    for name, executable in [('signalp', a.signalp), ('deeptmhmm2', a.deeptm)]:
        if not executable.is_file() or not os.access(executable, os.X_OK):
            raise ValueError(f'Missing executable: {executable}')
        help_text[name] = subprocess.check_output([str(executable), '--help'],
                                                 stderr=subprocess.STDOUT, text=True)
        python = executable.parent / 'python'
        packages[name] = json.loads(subprocess.check_output(
            [str(python), '-c', 'import json,importlib.metadata as m; '
             'print(json.dumps(sorted([(d.metadata["Name"],d.version) for d in m.distributions()])))'], text=True))
    for flag in ['--fastafile', '--organism', '--output_dir', '--mode', '--format']:
        if flag not in help_text['signalp']:
            raise ValueError(f'Installed SignalP lacks expected option {flag}')
    for flag in ['--model-dir', '--batch-size', '--device']:
        if flag not in help_text['deeptmhmm2']:
            raise ValueError(f'Installed DeepTMHMM2 lacks expected option {flag}')
    models = [a.model_dir / f'{kind}_{i}.ckpt' for kind in ['topology', 'memtype'] for i in range(5)]
    for model in models:
        if not model.is_file() or model.stat().st_size == 0:
            raise ValueError(f'Missing cached model; no model downloads launched: {model}')
        states[model] = helper.stamp(model)

    commands = {}
    for species in COUNTS:
        commands[species] = [
            [str(a.signalp), '--fastafile', str(a.out / 'inputs' / f'{species}.min10aa.faa'),
             '--organism', 'eukarya', '--output_dir', str(a.out / 'signalp6' / species),
             '--format', 'txt', '--mode', a.signalp_mode],
            [str(a.deeptm), str(a.out / 'inputs' / f'{species}.all.faa'),
             str(a.out / 'deeptmhmm2' / species), '--model-dir', str(a.model_dir),
             '--device', a.device, '--batch-size', str(a.batch_size)]]
        if '--torch_num_threads' in help_text['signalp']:
            commands[species][0].extend(['--torch_num_threads', str(a.cpu)])
        if '--threads' in help_text['deeptmhmm2']:
            commands[species][1].extend(['--threads', str(a.cpu)])
        for command in commands[species]:
            print('PLANNED:', shlex.join(command), flush=True)
    if any(helper.stamp(path) != state for path, state in states.items()):
        raise ValueError('Input/model changed during preflight')
    if not a.run:
        print('PREFLIGHT PASS. No prediction jobs launched/output directory created. Add --run.')
        return

    a.out.mkdir(parents=True, exist_ok=False)
    try:
        (a.out / 'inputs').mkdir()
        (a.out / 'logs').mkdir()
        models_sha = {}
        for model in models:
            print('HASH cached model:', model, flush=True)
            models_sha[str(model)] = helper.sha(model)
        merops_sha = {str(path): helper.sha(path) for path in [a.merops_fasta, *database_files]}
        for species, seqs in sequences.items():
            with (a.out / 'inputs' / f'{species}.status.tsv').open('x') as handle:
                writer = csv.writer(handle, delimiter='\t')
                writer.writerow(['Protein_ID', 'Length_aa', 'MD5', 'SignalP_eligible'])
                for key, seq in seqs.items():
                    writer.writerow([key, len(seq), hashlib.md5(seq.encode('ascii')).hexdigest(), len(seq) >= 10])
            for suffix, minimum in [('all', 1), ('min10aa', 10)]:
                path = a.out / 'inputs' / f'{species}.{suffix}.faa'
                with path.open('x') as handle:
                    for key, seq in seqs.items():
                        if len(seq) >= minimum:
                            handle.write(f'>{key}\n{seq}\n')
        derived = {str(path): helper.sha(path) for path in (a.out / 'inputs').glob('*.faa')}
        helper.write_json(a.out / 'run_manifest.json', dict(
            start_UTC=now(), input_provenance=sources, commands=commands, environment_packages=packages,
            executable_sha256={str(p): helper.sha(p) for p in (a.signalp, a.deeptm)},
            DeepTMHMM2_current_model_sha256=models_sha, derived_input_sha256=derived,
            BLAST_version=blast_version, MEROPS_database_sha256=merops_sha,
            MEROPS_rules=dict(evalue=1e-5, alignment_length_over_subject_length_min_percent=50,
                              max_target_seqs=50, seg='yes'),
            SignalP_mode=a.signalp_mode, SignalP_organism='eukarya',
            SignalP_historical_mode='NOT_ESTABLISHED', historical_model_identity='NOT_ESTABLISHED',
            old_results_modified=False, scope='All eleven species: SignalP, DeepTMHMM2, integration and MEROPS'))
        for name, value in help_text.items():
            (a.out / f'{name}.help.txt').write_text(value)
        summary = {}
        run_env = os.environ.copy()
        for variable in ['OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS']:
            run_env[variable] = str(a.cpu)
        for species, seqs in sequences.items():
            if any(helper.stamp(path) != state for path, state in states.items()):
                raise ValueError('Input/model/database changed before the next species job')
            for name, command in zip(['signalp6', 'deeptmhmm2'], commands[species]):
                destination = a.out / name / species
                destination.parent.mkdir(exist_ok=True)
                if destination.exists():
                    raise FileExistsError(f'Prediction output exists: {destination}')
                print('START:', species, name, now(), flush=True)
                with (a.out / 'logs' / f'{species}.{name}.log').open('x') as log:
                    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True, env=run_env)
            eligible = {k: s for k, s in seqs.items() if len(s) >= 10}
            sp_count = check_signalp(a.out / 'signalp6' / species / 'prediction_results.txt', eligible)
            tm_count = check_three_line(a.out / 'deeptmhmm2' / species / 'predicted_topologies.3line', seqs)
            for path in [a.out / 'deeptmhmm2' / species / 'predictions.json',
                         a.out / 'deeptmhmm2' / species / 'TMRs.gff3']:
                if not path.is_file():
                    raise ValueError(f'Missing expected output: {path}')
            data = json.loads((a.out / 'deeptmhmm2' / species / 'predictions.json').read_text())
            records = data.get('predictions', []) if isinstance(data, dict) else data
            ids = [str(row['id']).split()[0] for row in records if isinstance(row, dict) and row.get('id')]
            if len(ids) != len(set(ids)) or set(ids) != set(seqs):
                raise ValueError('DeepTMHMM2 JSON IDs do not exactly cover the submitted proteins')
            summary[species] = dict(primary_proteins=len(seqs), SignalP_records=sp_count,
                                    SignalP_excluded_lt10aa=len(seqs)-sp_count, DeepTMHMM2_records=tm_count)
            print('PASS:', species, summary[species], flush=True)
        if any(helper.stamp(path) != state for path, state in states.items()):
            raise ValueError('Original input/model changed during run')
        if any(helper.sha(Path(path)) != digest for path, digest in derived.items()):
            raise ValueError('Derived input changed during run')
        post_summary = integrate_and_merops(a, sequences, run_env, merops_meta)
        if any(helper.stamp(path) != state for path, state in states.items()):
            raise ValueError('Original input/model/database changed during analysis')
        output_hashes = {str(p.relative_to(a.out)): helper.sha(p)
                         for p in a.out.rglob('*') if p.is_file()}
        helper.write_json(a.out / 'COMPLETE.json', dict(status='UNIFORM11_COMPLETE',
                          finished_UTC=now(), prediction_summary=summary, summary=post_summary,
                          output_sha256=output_hashes, old_results_modified=False,
                          integration_status='COMPLETE', MEROPS_status='COMPLETE'))
        print('UNIFORM11 COMPLETE:', a.out, flush=True)
        print('Old outputs unchanged. Use --promote only after reviewing this completed run.')
    except (Exception, KeyboardInterrupt) as exc:
        helper.write_json(a.out / 'FAILED.json', dict(time_UTC=now(), error=str(exc),
                          note='Partial results preserved. Do not overwrite; inspect logs.'))
        raise


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f'STOPPED: {exc}')
