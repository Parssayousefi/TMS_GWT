import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import run_ds001927_cohort_supervisor as s


class SupervisorSafetyTests(unittest.TestCase):
    def setUp(self):
        (s.r.ROOT / 'tmp').mkdir(exist_ok=True)

    def test_shared_memory_reduces_concurrency_instead_of_stalling(self):
        self.assertEqual(s.worker_budget(160*1024**3),12)
        self.assertEqual(s.worker_budget(97*1024**3),9)
        self.assertEqual(s.worker_budget(25*1024**3),1)
        self.assertEqual(s.worker_budget(10*1024**3),0)

    def test_only_known_license_failures_are_retryable(self):
        self.assertTrue(s.temporary_failure('License checkout failed. License Manager Error -96'))
        for message in ('CONN output affine differs', 'Invalid deconvolution output',
                        'Incomplete run', 'Promotion checksum mismatch', 'No batch status created'):
            self.assertFalse(s.temporary_failure(message))

    def test_reused_process_id_is_not_adopted(self):
        with patch.object(s.psutil, 'Process') as proc:
            proc.return_value.create_time.return_value = 100.0
            proc.return_value.is_running.return_value = True
            self.assertFalse(s.same_process({'pid': 123, 'created': 90.0}))
            self.assertTrue(s.same_process({'pid': 123, 'created': 100.0}))

    def test_missing_or_changed_promoted_file_blocks_completion(self):
        with tempfile.TemporaryDirectory(dir=s.r.ROOT / 'tmp') as tmp:
            root = Path(tmp)
            log = root / 'logs' / 'batch'
            ts = root / 'stage/results/timeseries'
            log.mkdir(parents=True); ts.mkdir(parents=True)
            (log/'status.json').write_text(json.dumps({'phase': s.DONE, 'subjects': ['s001']}))
            scan = 'sub-s001_ses-ctr_task-restpre_run-1'
            (log/'manifest.json').write_text(json.dumps({'scans': [{'scan_id': scan}]}))
            (log/'hrf_validation.json').write_text(json.dumps([{'scan_id': scan}]))
            promoted = []
            for suffix in ('_timeseries.npy', '_timeseries_metadata.yaml', '_timeseries_deconv.npy',
                           '_timeseries_deconv_metadata.yaml', '_hrf.mat'):
                p = ts / ('dataset-ds001927_' + scan + suffix)
                p.write_bytes(b'validated payload')
                promoted.append({'path': str(p), 'sha256': s.r.sha(p)})
            inventory = log/'promoted_outputs.json'
            inventory.write_text(json.dumps(promoted))
            with patch.object(s, 'LOGS', root/'logs'), patch.object(s.r, 'STAGE', root/'stage'), patch.object(s.r, 'review_receipt'):
                s.verify_completion('batch')
                inventory.write_text(json.dumps(promoted[:-1]))
                with self.assertRaisesRegex(RuntimeError, 'inventory'):
                    s.verify_completion('batch')
                inventory.write_text(json.dumps(promoted))
                Path(promoted[0]['path']).write_bytes(b'changed')
                with self.assertRaisesRegex(RuntimeError, 'changed'):
                    s.verify_completion('batch')

    def test_cleanup_never_runs_without_output_validation(self):
        with tempfile.TemporaryDirectory(dir=s.r.ROOT / 'tmp') as tmp:
            with patch.object(s, 'LOGS', Path(tmp)), patch.object(s, 'verify_completion', side_effect=RuntimeError('invalid')), patch.object(s.subprocess, 'run') as run:
                with self.assertRaisesRegex(RuntimeError, 'invalid'):
                    s.cleanup('batch')
                run.assert_not_called()


if __name__ == '__main__':
    unittest.main()
