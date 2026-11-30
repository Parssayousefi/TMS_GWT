"""Exercise safety-relevant dispatch decisions without launching computation."""
import unittest

import run_ds001927_reviewed_queue as queue


class DispatchTests(unittest.TestCase):
    def setUp(self):
        self.complete = {"status": queue.FMRIPREP_DONE, "active_subject": None,
                         "completed_subjects": ["s002", "s003"],
                         "selected_subjects": ["s002", "s003"]}

    def test_only_validated_pilot_and_completed_cohort_allow_dispatch(self):
        self.assertTrue(queue.dependency_ready({"phase": queue.DONE}, self.complete))
        self.assertFalse(queue.dependency_ready({"phase": "hrf"}, self.complete))
        self.complete["status"] = "running"
        self.assertFalse(queue.dependency_ready({"phase": queue.DONE}, self.complete))

    def test_pilot_failure_and_user_pause_stop_dispatch(self):
        with self.assertRaises(RuntimeError):
            queue.dependency_ready({"phase": "failed"}, self.complete)
        self.complete["resume_requires_explicit_user_request"] = True
        with self.assertRaises(RuntimeError):
            queue.dependency_ready({"phase": queue.DONE}, self.complete)

    def test_incomplete_cohort_receipt_cannot_release_workers(self):
        self.complete["completed_subjects"] = ["s002"]
        self.assertFalse(queue.dependency_ready({"phase": queue.DONE}, self.complete))

    def test_memory_and_cpu_headroom_are_both_required(self):
        self.assertTrue(queue.resource_ready(130 * 1024**3, 20, 12))
        self.assertFalse(queue.resource_ready(100 * 1024**3, 20, 12))
        self.assertFalse(queue.resource_ready(150 * 1024**3, 90, 12))


if __name__ == "__main__":
    unittest.main()
