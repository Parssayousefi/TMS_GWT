"""Dispatch one explicitly reviewed batch after the pilot and fMRIPrep finish.

This is a bounded compute dependency, not an anatomical approval or PID release.
An existing queue directory is never reused; failures require inspection.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

import psutil

import run_ds001927_downstream as runner


DONE = "deconvolution_complete_awaiting_common_coverage_release"
FMRIPREP_DONE = "fmriprep_queue_complete_visual_review_pending"
LOGS = runner.ROOT / "logs/ds001927_downstream_20261127"


def dependency_ready(downstream, fmriprep):
    if downstream["phase"] == "failed":
        raise RuntimeError("Preceding downstream batch failed; inspect before scaling up")
    if fmriprep["status"] not in ("running", FMRIPREP_DONE):
        raise RuntimeError("fMRIPrep queue is paused or stopped; automatic dispatch cancelled")
    if fmriprep.get("resume_requires_explicit_user_request"):
        raise RuntimeError("User pause requires fresh authorization")
    return (downstream["phase"] == DONE and fmriprep["status"] == FMRIPREP_DONE
            and fmriprep.get("active_subject") is None
            and set(fmriprep["completed_subjects"]) == set(fmriprep["selected_subjects"]))


def resource_ready(available_bytes, cpu_percent, workers):
    # Preserve the production script's conservative 9 GiB/CONN-worker allowance,
    # with a further 16 GiB of available memory left for transient activity.
    return available_bytes >= (9 * workers + 16) * 1024**3 and cpu_percent <= 60


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subjects", nargs="+", required=True)
    parser.add_argument("--batch", required=True)
    parser.add_argument("--after-batch", required=True)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    if any(not re.fullmatch(r"[a-z0-9_]+", x) for x in (args.batch, args.after_batch)):
        raise ValueError("Invalid batch identifier")
    if args.batch == args.after_batch or len(set(args.subjects)) != len(args.subjects):
        raise ValueError("Self-dependency or duplicate subjects")
    if not 1 <= args.workers <= 16:
        raise ValueError("Worker count outside reviewed budget")
    runner.verify_production()
    scans, reviews = runner.selected_runs(args.subjects)
    dependency_path = LOGS / args.after_batch / "status.json"
    dependency = json.loads(dependency_path.read_text())
    if set(args.subjects) & set(dependency["subjects"]):
        raise ValueError("Queued batch overlaps the preceding batch")
    runner_path = runner.ROOT / "setup/run_ds001927_downstream.py"
    expected_runner_sha = runner.sha(runner_path)
    queue_dir = LOGS / (args.batch + "_queue")
    state = {"subjects": args.subjects, "batch": args.batch,
             "after_batch": args.after_batch, "workers": args.workers,
             "n_scans": len(scans), "qc_reviews": reviews,
             "runner_sha256": expected_runner_sha,
             "created_utc": runner.now(), "phase": "waiting_for_dependencies",
             "analysis_release": False, "pid_started": False}
    print(json.dumps(state), flush=True)
    if not args.execute:
        return
    queue_dir.mkdir(exist_ok=False)
    state_path = queue_dir / "status.json"
    state["queue_pid"] = os.getpid()
    runner.save(state_path, state)
    deadline = time.monotonic() + 24 * 60 * 60
    try:
        while True:
            if time.monotonic() > deadline:
                raise TimeoutError("Dependencies/resources not available within 24 hours")
            downstream = json.loads(dependency_path.read_text())
            fmriprep = json.loads((runner.PROV / "cohort_queue.json").read_text())
            ready = dependency_ready(downstream, fmriprep)
            memory = psutil.virtual_memory().available
            cpu = psutil.cpu_percent(interval=1)
            state.update(updated_utc=runner.now(), dependency_phase=downstream["phase"],
                         fmriprep_status=fmriprep["status"],
                         available_ram_gib=round(memory / 1024**3, 1), host_cpu_percent=cpu)
            runner.save(state_path, state)
            if ready and resource_ready(memory, cpu, args.workers):
                active = subprocess.run(["docker", "--context", "desktop-linux", "ps", "--filter",
                                         "name=ds001927", "--format", "{{.Names}}"],
                                        capture_output=True, text=True, check=True)
                if not active.stdout.strip():
                    break
            time.sleep(30)
        if runner.sha(runner_path) != expected_runner_sha:
            raise RuntimeError("Downstream adapter changed since queue creation")
        runner.verify_production()
        current_scans, current_reviews = runner.selected_runs(args.subjects)
        if current_scans != scans or current_reviews != reviews:
            raise RuntimeError("Inputs or reviewed evidence changed while waiting")
        command = [sys.executable, "-X", "utf8", "-u", str(runner_path),
                   "--subjects", *args.subjects, "--batch", args.batch,
                   "--conn-workers", str(args.workers), "--io-workers", "2",
                   "--hrf-workers", str(args.workers), "--execute"]
        state.update(phase="dispatching", command=command, updated_utc=runner.now())
        runner.save(state_path, state)
        with (queue_dir / "batch_stdout.log").open("x", encoding="utf-8") as stream:
            child = subprocess.Popen(command, cwd=runner.ROOT, stdout=stream,
                                     stderr=subprocess.STDOUT,
                                     creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            state.update(phase="running", child_pid=child.pid, started_utc=runner.now())
            runner.save(state_path, state)
            code = child.wait()
        final = json.loads((LOGS / args.batch / "status.json").read_text())
        if code != 0 or final["phase"] != DONE:
            raise RuntimeError("Queued batch did not complete validation")
        state.update(phase=DONE, completed_utc=runner.now(), updated_utc=runner.now())
        runner.save(state_path, state)
    except BaseException as exc:
        state.update(phase="failed", error=type(exc).__name__ + ": " + str(exc),
                     updated_utc=runner.now())
        runner.save(state_path, state)
        raise


if __name__ == "__main__":
    main()
