#!/usr/bin/env bash
# Read-only audit of the completed raw BRAKER3 run; not a release rebuild.
source "$(dirname "$0")/00_config.sh"
RUN="$ANNO/results/braker3_etp_v1_retry2"
python3 - "$RUN" <<'PYTHON'
from pathlib import Path
from collections import Counter
import json
import sys
run = Path(sys.argv[1])
for name in ('braker.log', 'braker.gff3', 'braker.gtf', 'braker.aa', 'braker.codingseq'):
    p = run / name
    if not p.is_file() or p.stat().st_size == 0:
        raise SystemExit(f'Missing or empty: {p}')
if 'BRAKER RUN FINISHED' not in (run / 'braker.log').read_text():
    raise SystemExit('Completion marker missing from braker.log')
features = Counter()
with (run / 'braker.gff3').open() as handle:
    for line in handle:
        if line.startswith('##FASTA'):
            break
        if line.startswith('#') or not line.strip():
            continue
        cols = line.rstrip('\n').split('\t')
        if len(cols) != 9:
            raise SystemExit('Malformed GFF3 feature row')
        features[cols[2]] += 1
counts = {}
for name in ('braker.aa', 'braker.codingseq'):
    with (run / name).open() as handle:
        counts[name] = sum(line.startswith('>') for line in handle)
expected = {'gene': 9241, 'mRNA': 11471}
for key, value in expected.items():
    if features[key] != value:
        raise SystemExit(f'Unexpected {key} count: {features[key]} (expected {value})')
if any(n != 11471 for n in counts.values()):
    raise SystemExit(f'Unexpected FASTA record counts: {counts}')
print(json.dumps({'run': str(run), 'status': 'completed_raw_predictions',
                  'features': dict(features), 'fasta_records': counts}, indent=2))
print('PASS: historical raw counts and completion marker; no files changed.')
print('Selected release: 9,234 genes / 11,464 isoforms after separate filtered7 review.')
PYTHON
