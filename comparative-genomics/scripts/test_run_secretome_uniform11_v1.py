import contextlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

path = Path(__file__).with_name('run_secretome_uniform11_v1.py')
spec = importlib.util.spec_from_file_location('uniform11', path)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class Tests(unittest.TestCase):
    def fixture(self, root):
        stage = root / '06_secretome/_uniform11_run_v1'
        stage.parent.mkdir()
        (stage.parent / 'old_marker').write_text('old nine-species results')
        source = root / '02_standardized_data/proteins_primary'
        base = root / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input'
        source.mkdir(parents=True)
        base.mkdir(parents=True)
        self.counts = {'S_cotti': 2, 'S_solidus': 3}
        for species, count in self.counts.items():
            fasta = ''.join(f'>g{i}.t1\nMAKMAKMAKMAK\n' for i in range(count))
            (source / f'{species}.faa').write_text(fasta)
            (base / f'{species}.faa').write_text(fasta)
        model = root / 'models'
        model.mkdir()
        for kind in ['topology', 'memtype']:
            for i in range(5):
                (model / f'{kind}_{i}.ckpt').write_text('synthetic weight')
        binaries = root / 'bin'
        binaries.mkdir()
        for name in ['signalp6', 'dtm2', 'blastp']:
            p = binaries / name
            p.write_text('synthetic executable')
            p.chmod(0o700)
        db = root / 'merops'
        db.mkdir()
        library = db / 'pepunit.lib'
        library.write_text('>MER0001 - test enzyme [C01.001]#C01#\nMAKMAKMAKMAK\n')
        for suffix in ['pin', 'psq', 'phr']:
            (db / f'merops_pepunit.{suffix}').write_text('synthetic index')
        self.root, self.stage = root, stage
        self.digest = runner.helper.sha(base / 'S_cotti.faa')
        self.argv = ['runner', '--root', str(root), '--out', str(stage),
                     '--signalp', str(binaries / 'signalp6'), '--deeptm', str(binaries / 'dtm2'),
                     '--blastp', str(binaries / 'blastp'), '--model-dir', str(model),
                     '--merops-db', str(db / 'merops_pepunit'), '--merops-fasta', str(library)]

    def version(self, cmd, **kwargs):
        if cmd[:3] == ['ps', '-eo', 'pid=,args=']:
            return ''
        if '-version' in cmd:
            return 'blastp: test version'
        if '--help' in cmd:
            return '--fastafile --organism --output_dir --mode --format --model-dir --batch-size --device --threads'
        return '[["synthetic-package", "test"]]'

    def fake_run(self, cmd, **kwargs):
        name = Path(cmd[0]).name
        if name == 'signalp6':
            inp = Path(cmd[cmd.index('--fastafile')+1])
            seqs, _ = runner.helper.proteins(inp, self.counts[inp.stem.split('.')[0]])
            out = Path(cmd[cmd.index('--output_dir')+1])
            out.mkdir()
            (out / 'prediction_results.txt').write_text('# SignalP-6.0\n' + ''.join(
                f'{key}\t{"SP" if i == 0 else "OTHER"}\n' for i, key in enumerate(seqs)))
        elif name == 'dtm2':
            inp, out = Path(cmd[1]), Path(cmd[2])
            seqs, _ = runner.helper.proteins(inp, self.counts[inp.stem.split('.')[0]])
            out.mkdir()
            (out / 'predicted_topologies.3line').write_text(''.join(
                f'>{key}\n{seq}\n{"I" * len(seq)}\n' for key, seq in seqs.items()))
            (out / 'predictions.json').write_text(json.dumps([
                dict(id=k, type='Globular', topology_string='I'*len(s),
                     segments=[dict(name='inside', start=1, end=len(s))]) for k, s in seqs.items()]))
            (out / 'TMRs.gff3').write_text('##gff-version 3\n')
        else:
            Path(cmd[cmd.index('-out')+1]).write_text(
                'g0.t1\tMER0001\t90\t12\t0\t0\t1\t12\t1\t12\t1e-9\t90\t12\t12\n')

    def execute(self, run=False):
        with patch.object(sys, 'argv', self.argv + (['--run'] if run else [])), \
             patch.object(runner, 'COUNTS', self.counts), \
             patch.object(runner.helper, 'PRIMARY_SHA', self.digest), \
             patch.object(runner.subprocess, 'check_output', side_effect=self.version), \
             patch.object(runner.subprocess, 'run', side_effect=self.fake_run) as jobs, \
             contextlib.redirect_stdout(io.StringIO()):
            runner.main()
            return jobs.call_count

    def test_actual_default_counts(self):
        self.assertEqual(len(runner.COUNTS), 11)
        self.assertEqual(sum(runner.COUNTS.values()), 161409)

    def test_cotti_uses_release_without_standardized_link(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root)
            standardized = root / '02_standardized_data/proteins_primary/S_cotti.faa'
            standardized.unlink()
            release = root / 'release_primary.fa'
            baseline = root / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input/S_cotti.faa'
            release.write_bytes(baseline.read_bytes())
            source, frozen = runner.input_paths(root, 'S_cotti', release)
            self.assertEqual(source, release)
            self.assertEqual(frozen, baseline)
            self.assertFalse(standardized.exists())

    def test_missing_standardized_input_falls_back_to_frozen(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root)
            standardized = root / '02_standardized_data/proteins_primary/S_solidus.faa'
            standardized.unlink()
            with contextlib.redirect_stdout(io.StringIO()):
                source, baseline = runner.input_paths(root, 'S_solidus', root / 'missing_release.fa')
            self.assertEqual(source, baseline)
            self.assertTrue(source.is_file())
            self.assertFalse(standardized.exists())

    def test_missing_frozen_baseline_is_not_bypassed(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root)
            baseline = root / '04_orthofinder/runs/exploratory11_scotti_filtered7_v1/input/S_cotti.faa'
            baseline.unlink()
            with self.assertRaisesRegex(FileNotFoundError, 'Frozen eleven-species'):
                runner.input_paths(root, 'S_cotti', root / 'missing_release.fa')

    def test_merops_windows_punctuation_read_without_modifying_source(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'pepunit.lib'
            original = b'>MER0001 - test\x96enzyme [C01.001]#C01#\nMAKMAKMAKMAK\n'
            p.write_bytes(original)
            with contextlib.redirect_stdout(io.StringIO()):
                metadata = runner.merops_metadata(p)
            self.assertEqual(metadata['MER0001'][0], 'test\u2013enzyme')
            self.assertEqual(metadata['MER0001'][3], 12)
            self.assertEqual(p.read_bytes(), original)

    def test_merops_nonascii_sequence_not_silently_replaced(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'pepunit.lib'
            p.write_bytes(b'>MER0001 - test [C01.001]#C01#\nMAK\x96MAK\n')
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError, 'invalid MEROPS sequence'):
                    runner.merops_metadata(p)

    def test_merops_internal_spaces_are_not_residues(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'pepunit.lib'
            original = (b'>MER0031642 - CPXaC peptidase [C01.164]#C01A#\n'
                        b'A DRANAAK\nTN QVDYDI\n')
            p.write_bytes(original)
            with contextlib.redirect_stdout(io.StringIO()):
                metadata = runner.merops_metadata(p)
            self.assertEqual(metadata['MER0031642'][3], len(b'ADRANAAKTNQVDYDI'))
            self.assertEqual(metadata['MER0031642'][2], 'C01A')
            self.assertEqual(p.read_bytes(), original)

    def test_merops_ascii_tabs_normalized_but_nonascii_space_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'pepunit.lib'
            p.write_bytes(b'>MER1 - enzyme [C01.001]#C01#\nMA\tK\n')
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(runner.merops_metadata(p)['MER1'][3], 3)
            p.write_bytes(b'>MER1 - enzyme [C01.001]#C01#\nMA\xa0K\n')
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError, 'invalid MEROPS sequence'):
                    runner.merops_metadata(p)

    def test_preflight_no_outputs_or_jobs(self):
        with tempfile.TemporaryDirectory() as d:
            self.fixture(Path(d))
            self.assertEqual(self.execute(), 0)
            self.assertFalse(self.stage.exists())

    def test_full_synthetic_pipeline(self):
        with tempfile.TemporaryDirectory() as d:
            self.fixture(Path(d))
            self.assertEqual(self.execute(True), 6)
            done = json.loads((self.stage / 'COMPLETE.json').read_text())
            self.assertEqual(done['status'], 'UNIFORM11_COMPLETE')
            self.assertEqual(done['summary']['S_cotti']['classical'], 1)
            self.assertEqual(done['summary']['S_solidus']['MEROPS']['Protease'], 1)
            self.assertTrue((self.stage.parent / 'old_marker').exists())

    def test_promotion_archives_old_data(self):
        with tempfile.TemporaryDirectory() as d:
            self.fixture(Path(d))
            self.execute(True)
            with patch.object(runner, 'COUNTS', self.counts), \
                 patch.object(runner.subprocess, 'check_output', side_effect=self.version), \
                 contextlib.redirect_stdout(io.StringIO()):
                runner.promote(self.root, self.stage)
            old_archives = list(self.root.glob('06_secretome.archive_before_uniform11_*'))
            self.assertEqual(len(old_archives), 1)
            self.assertEqual((old_archives[0] / 'old_marker').read_text(), 'old nine-species results')
            self.assertTrue((self.root / '06_secretome/integrated_final/secretome_summary.tsv').is_file())
            self.assertTrue((self.root / '06_secretome/PROMOTION.json').is_file())

    def test_promotion_changed_output_refused(self):
        with tempfile.TemporaryDirectory() as d:
            self.fixture(Path(d))
            self.execute(True)
            (self.stage / 'README.txt').write_text('modified')
            with patch.object(runner, 'COUNTS', self.counts):
                with self.assertRaisesRegex(ValueError, 'output changed'):
                    runner.promote(self.root, self.stage)
            self.assertTrue((self.stage.parent / 'old_marker').is_file())

    def test_promotion_failed_rename_rolls_back(self):
        with tempfile.TemporaryDirectory() as d:
            self.fixture(Path(d))
            self.execute(True)
            original = Path.rename
            def fail_once(path, target):
                if path.name.startswith('06_secretome.uniform11_ready_') and Path(target).name == '06_secretome':
                    raise OSError('synthetic promotion failure')
                return original(path, target)
            with patch.object(runner, 'COUNTS', self.counts), \
                 patch.object(runner.subprocess, 'check_output', side_effect=self.version), \
                 patch.object(Path, 'rename', fail_once):
                with self.assertRaisesRegex(OSError, 'synthetic promotion failure'):
                    runner.promote(self.root, self.stage)
            self.assertTrue((self.stage.parent / 'old_marker').is_file())
            self.assertTrue((self.stage / 'COMPLETE.json').is_file())

    def test_name_field_is_parsed(self):
        record = dict(type='Alpha TM', topology_string='I'*40+'M'*10,
                      segments=[dict(name='inside', start=1, end=40), dict(name='TMhelix', start=41, end=50)])
        self.assertEqual(runner.topology_record(record, 'A'*50)[2], [41])

    def test_missing_or_unknown_segments_not_zero_tm(self):
        with self.assertRaises(ValueError):
            runner.topology_record(dict(type='Globular', topology_string='I'*12), 'A'*12)
        with self.assertRaises(ValueError):
            runner.topology_record(dict(type='Alpha TM', topology_string='M'*12,
                                   segments=[dict(name='UNKNOWN', start=1, end=12)]), 'A'*12)

    def test_merops_filter_then_best_hit(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'hits.tsv'
            p.write_text('x\tMER1\t90\t4\t0\t0\t1\t4\t1\t4\t1e-20\t100\t12\t12\n'
                         'x\tMER2\t70\t12\t0\t0\t1\t12\t1\t12\t1e-8\t80\t12\t12\n')
            result = runner.best_merops(p, {'x': 'A'*12}, {'MER1': ('', '', 'C01', 12), 'MER2': ('', '', 'I01', 12)})
            self.assertEqual(result['x']['subject'], 'MER2')


if __name__ == '__main__':
    unittest.main()
