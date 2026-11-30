"""Regression checks for the new dataset's external gate and runtime isolation."""
import copy
import json
import re
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np

import run_ds001927_downstream as runner


class DownstreamGuardTests(unittest.TestCase):
    def setUp(self):
        (runner.ROOT / "tmp").mkdir(exist_ok=True)
        # Synthetic protocol fixture: tests must not require participant QC data.
        self.run = {
            "subject": "sub-s001", "session": "fro", "task": "restpre",
            "files_complete": True, "file_errors": [], "run_motion_gate_pass": True,
            "motion": {
                "motion_gate_pass": True, "input_errors": [], "review_reasons": [],
                "motion_checks": {"mean_fd": True, "high_fd_fraction": True},
                "trim_first_volumes": 8, "n_retained_volumes": 592,
                "first_retained_original_index": 8, "last_retained_original_index": 599,
                "interior_frames_removed": 0, "automatic_censoring_applied": False,
            },
        }

    def test_reviewed_window_is_preserved(self):
        self.assertEqual(runner.validate_run(self.run, "s001"), 8)

    def test_motion_failure_cannot_be_bypassed(self):
        bad = copy.deepcopy(self.run)
        bad["run_motion_gate_pass"] = False
        with self.assertRaises(ValueError):
            runner.validate_run(bad, "s001")

    def test_wrong_participant_is_rejected(self):
        with self.assertRaises(ValueError):
            runner.validate_run(self.run, "s002")

    def test_nonprefix_or_censored_window_is_rejected(self):
        for field, value in (("interior_frames_removed", 1), ("last_retained_original_index", 598),
                             ("trim_first_volumes", 5), ("review_reasons", ["non-prefix NSS"])):
            bad = copy.deepcopy(self.run)
            bad["motion"][field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                runner.validate_run(bad, "s001")

    def test_production_qc_bridge_checks_all_identity_fields(self):
        gate = runner.ReviewedWindowGate({"subject": "s001", "session": "fro", "task": "restpre"})
        self.assertEqual(gate.get_status("s001", "fro", "restpre"), "PASS")
        for key in (("s002", "fro", "restpre"), ("s001", "ctr", "restpre"), ("s001", "fro", "restpost")):
            with self.assertRaises(ValueError):
                gate.get_status(*key)

    def test_runtime_copies_keep_numerical_definitions(self):
        with tempfile.TemporaryDirectory(dir=runner.ROOT / "tmp") as temporary:
            log = Path(temporary)
            log.resolve().relative_to((runner.ROOT / "tmp").resolve())
            stage = log / "stage"
            scripts = stage / "scripts/preprocessing"
            scripts.mkdir(parents=True)
            for name in ("step01b_conn_denoise.m", "step02_hrf_deconvolution_matlab.m"):
                content = (runner.ROOT / "pipeline/scripts/preprocessing" / name).read_bytes()
                declaration = ("project_dir = '" + str(stage) + "';").encode()
                content, count = re.subn(rb"project_dir = '[^']+';", lambda _: declaration,
                                         content, count=1)
                self.assertEqual(count, 1)
                (scripts / name).write_bytes(content)
            with patch.object(runner, "STAGE", stage):
                for kind in ("conn", "hrf"):
                    target = runner.runtime_copy(kind, 6, log / "batch", log)
                    source = json.loads((log / (kind + "_source.json")).read_text())
                    self.assertEqual(source["workers"], 6)
                    self.assertIn(b"N_WORKERS = 6;", target.read_bytes())
                    self.assertEqual(runner.sha(source["source"]), source["source_sha256"])

    def test_conn_export_uses_saved_analysis_grid_not_fmriprep_dimensions(self):
        affine = np.array([[-2., 0, 0, 90], [0, 2, 0, -126], [0, 0, 2, -72], [0, 0, 0, 1]])
        reference = SimpleNamespace(shape=(91, 109, 91), affine=affine)
        valid = SimpleNamespace(shape=(91, 109, 91, 592), affine=affine.copy())
        runner.validate_conn_grid(valid, reference, 592)
        for shape in ((97, 115, 97, 592), (91, 109, 91, 591)):
            with self.subTest(shape=shape), self.assertRaises(RuntimeError):
                runner.validate_conn_grid(SimpleNamespace(shape=shape, affine=affine), reference, 592)

    def test_conn_export_rejects_shifted_or_flipped_world_coordinates(self):
        reference = SimpleNamespace(shape=(91, 109, 91), affine=np.eye(4))
        for index, value in (((0, 0), -1), ((0, 3), 2)):
            wrong = reference.affine.copy()
            wrong[index] = value
            with self.subTest(index=index), self.assertRaises(RuntimeError):
                runner.validate_conn_grid(SimpleNamespace(shape=(91, 109, 91, 592), affine=wrong), reference, 592)


if __name__ == "__main__":
    unittest.main()
