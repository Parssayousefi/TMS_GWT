"""Persistent, outcome-blind queue for all reviewed ds001927 participants.

No numerical preprocessing is changed. Completed outputs are checksum-verified
before skipping work or removing regenerable batch scratch. QC failures are
held for review; independent participants continue. Never bypass a user pause.
"""
import argparse
import ctypes
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

import psutil
import run_ds001927_downstream as r

LOGS = r.ROOT / 'logs/ds001927_downstream_20261127'
RUN = LOGS / 'full_cohort_20261128'
DONE = 'deconvolution_complete_awaiting_common_coverage_release'
RUNNER = r.ROOT / 'setup/run_ds001927_downstream.py'
SUBJECTS = ['s%03d' % i for i in range(1, 24)]
NO_WINDOW = getattr(subprocess, 'CREATE_NO_WINDOW', 0)


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def same_process(identity):
    try:
        proc = psutil.Process(identity['pid'])
        return abs(proc.create_time() - identity['created']) < .01 and proc.is_running()
    except (psutil.NoSuchProcess, psutil.AccessDenied, KeyError):
        return False


def process_identity(pid):
    return {'pid': pid, 'created': psutil.Process(pid).create_time()}


def temporary_failure(text):
    text = text.lower()
    # Narrow allowlist: no geometry, missing outputs, numerical or QC failures.
    return any(x in text for x in ('license manager error -96',
        'license manager error -15', 'licensing error: -96',
        'license checkout failed', 'unable to connect to the license server'))


def verify_completion(batch):
    log = LOGS / batch
    status = read(log / 'status.json')
    if status['phase'] != DONE:
        raise RuntimeError('Batch has not completed: ' + batch)
    promoted = read(log / 'promoted_outputs.json')
    manifest = read(log / 'manifest.json')['scans']
    expected = set()
    for e in manifest:
        prefix = 'dataset-ds001927_' + e['scan_id']
        for suffix in ('_timeseries.npy', '_timeseries_metadata.yaml',
                       '_timeseries_deconv.npy', '_timeseries_deconv_metadata.yaml', '_hrf.mat'):
            expected.add(str((r.STAGE / 'results/timeseries' / (prefix + suffix)).resolve()))
    paths = [str(Path(p['path']).resolve()) for p in promoted]
    if len(paths) != len(set(paths)) or set(paths) != expected:
        raise RuntimeError('Incomplete or duplicate promoted output inventory')
    for entry in promoted:
        if r.sha(entry['path']) != entry['sha256']:
            raise RuntimeError('Promoted output changed: ' + entry['path'])
    validation = read(log / 'hrf_validation.json')
    if {x['scan_id'] for x in validation} != {x['scan_id'] for x in manifest}:
        raise RuntimeError('Signal validation is incomplete')
    for subject in status['subjects']:
        r.review_receipt(subject)
    return status, promoted


def cleanup(batch):
    log = LOGS / batch
    if (log / 'cleanup_complete.json').exists():
        return
    status, promoted = verify_completion(batch)
    root = (r.STORAGE / 'downstream' / batch).resolve()
    if root.parent != (r.STORAGE / 'downstream').resolve():
        raise RuntimeError('Scratch root escaped allowed directory')
    project = root / 'results/timeseries_intermediate/ds001927/conn_project/conn_ds001927.mat'
    archive = log / 'conn_ds001927_archived.mat'
    if project.exists():
        shutil.copy2(project, archive)
        if r.sha(archive) != r.sha(project):
            raise RuntimeError('Project archive failed')
    elif not archive.exists():
        raise RuntimeError('No archived CONN settings; refusing cleanup')
    r.save(log / 'cleanup_authorization.json', dict(batch=str(root),
        validated_promoted_outputs=True, promoted_files=len(promoted),
        validated_utc=r.now(), project_sha256=r.sha(archive),
        preserved='All source BIDS/fMRIPrep data, promoted signals/HRFs, batch signals, logs and CONN settings'))
    result = subprocess.run(['powershell.exe', '-NoProfile', '-File',
        str(r.ROOT / 'setup/cleanup_ds001927_scratch.ps1'), '-Batch', batch],
        capture_output=True, text=True, creationflags=NO_WINDOW)
    if result.returncode:
        raise RuntimeError('Scratch cleanup failed: ' + result.stderr[-1000:])
    r.save(log / 'cleanup_complete.json', dict(completed_utc=r.now(), output=result.stdout))


def clean_orphan_displays():
    """Only our completed batches' R2025a displays with both parents dead."""
    inventory = list(psutil.process_iter(['pid', 'ppid', 'name', 'exe', 'cmdline', 'create_time']))
    alive = {p.pid for p in inventory}
    removed = []
    trusted = Path('C:/Program Files/MATLAB/R2025a').resolve()
    completed_tmp = []
    for status_path in LOGS.glob('*/status.json'):
        st = read(status_path)
        if st.get('phase') == DONE and (status_path.parent / 'promoted_outputs.json').exists():
            completed_tmp.append(str(r.STORAGE / 'downstream' / status_path.parent.name / 'tmp').lower() + '\\')
    for p in inventory:
        info = p.info
        if (info['name'] or '').lower() != 'matlabwindow.exe' or not info['exe']:
            continue
        try:
            Path(info['exe']).resolve().relative_to(trusted)
            args = ' '.join(info['cmdline'] or [])
            if not any(folder in args.replace('/', '\\').lower() for folder in completed_tmp):
                continue
            declared = re.search(r'--parentpid[= ]+(\d+)', args)
            if declared is None or int(declared.group(1)) in alive or info['ppid'] in alive:
                continue
            # Recheck identities and parents immediately before termination.
            if not same_process({'pid': p.pid, 'created': info['create_time']}):
                continue
            if psutil.pid_exists(info['ppid']) or psutil.pid_exists(int(declared.group(1))):
                continue
            p.terminate()
            removed.append({'pid': p.pid, 'created': info['create_time'], 'parentpid': int(declared.group(1))})
        except (ValueError, psutil.NoSuchProcess, psutil.AccessDenied):
            continue
    if removed:
        # Release Windows file handles before deleting that completed batch's tmp.
        for item in removed:
            try:
                psutil.Process(item['pid']).wait(timeout=3)
            except (psutil.NoSuchProcess, psutil.TimeoutExpired):
                pass
        with (RUN / 'orphan_display_cleanup.jsonl').open('a', encoding='utf-8') as f:
            f.write(json.dumps({'utc': r.now(), 'removed': removed}) + '\n')
    return removed


def completed_batches():
    found = {}
    for path in sorted(LOGS.glob('*/status.json')):
        state = read(path)
        if state.get('phase') != DONE or not (path.parent / 'promoted_outputs.json').exists():
            continue
        verified, _ = verify_completion(path.parent.name)
        for subject in verified['subjects']:
            if subject in found:
                raise RuntimeError('Duplicate completed subject: ' + subject)
            found[subject] = path.parent.name
    return found


def pause_requested():
    return (RUN / 'PAUSE').exists()


def worker_budget(available_bytes):
    # The other project may have its own MATLAB pool. Continue at a smaller
    # batch concurrency instead of waiting indefinitely for 12-worker memory.
    return max(0, min(12, int((available_bytes / 1024**3 - 16) // 9)))


def write_state(state, **changes):
    state.update(changes, updated_utc=r.now())
    r.save(RUN / 'status.json', state)


def wait_child(state, active, child=None):
    batch = active['batch']
    last_activity = time.monotonic()
    last_progress = None
    while same_process(active['process']):
        phase_path = LOGS / batch / 'status.json'
        phase = read(phase_path).get('phase') if phase_path.exists() else 'starting'
        progress = [(p.name, p.stat().st_size, p.stat().st_mtime) for p in (LOGS / batch).glob('*.log')]
        if progress != last_progress:
            last_activity, last_progress = time.monotonic(), progress
        write_state(state, phase='processing', active=active, batch_phase=phase,
                    pause_after_current_batch=pause_requested(),
                    needs_attention=(time.monotonic() - last_activity > 3600),
                    cpu_percent=psutil.cpu_percent(),
                    available_ram_gib=round(psutil.virtual_memory().available / 1024**3, 1))
        time.sleep(15)
    if child is not None:
        child.wait()
    path = LOGS / batch / 'status.json'
    return read(path) if path.exists() else {'phase': 'failed', 'error': 'No batch status created'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--adopt-batch')
    parser.add_argument('--adopt-pid', type=int)
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    r.verify_production()
    scans, reviews = r.selected_runs(SUBJECTS)
    expected_sha = r.sha(RUNNER)
    print(json.dumps({'participants': len(SUBJECTS), 'passing_scans': len(scans),
        'workers': 12, 'io_workers': 4, 'runner_sha256': expected_sha}), flush=True)
    if not args.execute:
        return
    RUN.mkdir(parents=True, exist_ok=True)
    # OS-released exclusive byte lock: survives a crash without a stale lock trap.
    import msvcrt
    lock = (RUN / 'supervisor.lock').open('a+b')
    lock.seek(0)
    if lock.read(1) == b'':
        lock.write(b'0'); lock.flush()
    lock.seek(0)
    msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
    try:
        previous = read(RUN / 'status.json') if (RUN / 'status.json').exists() else {}
        if previous and previous['runner_sha256'] != expected_sha:
            raise RuntimeError('Pinned adapter changed; review before resuming')
        if previous and previous['qc_reviews'] != reviews:
            raise RuntimeError('QC evidence changed while queue was paused')
        state = dict(previous) if previous else dict(created_utc=r.now(), runner_sha256=expected_sha,
            qc_reviews=reviews, selected_subjects=SUBJECTS, held={}, attempts={}, active=None)
        write_state(state, supervisor=process_identity(os.getpid()), phase='starting')
        if not ctypes.windll.kernel32.SetThreadExecutionState(0x80000001):
            raise RuntimeError('Unable to prevent automatic system sleep')
        if args.adopt_batch and not state.get('active'):
            if not re.fullmatch(r'[a-z0-9_]+', args.adopt_batch) or not args.adopt_pid:
                raise ValueError('Adoption needs explicit batch and PID')
            status = read(LOGS / args.adopt_batch / 'status.json')
            if status['phase'] != DONE:
                proc = psutil.Process(args.adopt_pid)
                cmd = proc.cmdline()
                if '--batch' not in cmd or cmd[cmd.index('--batch') + 1] != args.adopt_batch or str(RUNNER).lower() not in ' '.join(cmd).replace('/', '\\').lower():
                    raise RuntimeError('Adoption PID/command mismatch')
                state['active'] = dict(batch=args.adopt_batch, subjects=status['subjects'], process=process_identity(args.adopt_pid))
                write_state(state)
        completed = completed_batches()
        write_state(state, completed_subjects=sorted(completed))
        while True:
            active = state.get('active')
            if active:
                final = wait_child(state, active)
                batch = active['batch']
                if final.get('phase') == DONE:
                    verify_completion(batch)
                    for subject in active['subjects']:
                        completed[subject] = batch
                    try:
                        clean_orphan_displays()
                        cleanup(batch)
                    except Exception as exc:
                        state.setdefault('cleanup_warnings', {})[batch] = str(exc)
                else:
                    text = final.get('error', '')
                    for path in (LOGS / batch).glob('*.log'):
                        text += path.read_text(errors='replace')[-20000:]
                    retry = temporary_failure(text)
                    for subject in active['subjects']:
                        count = state['attempts'].get(subject, 0)
                        if not retry or count >= 3:
                            state['held'][subject] = {'batch': batch, 'error': final.get('error', 'Process stopped'), 'temporary_failure': retry}
                    state['active'] = None
                    write_state(state, last_batch_error=final, retryable=retry)
                    if retry:
                        for _ in range(20):
                            if pause_requested(): break
                            write_state(state, phase='temporary_failure_backoff')
                            time.sleep(15)
                write_state(state, active=None, completed_subjects=sorted(completed))
            if pause_requested():
                write_state(state, phase='paused_by_user')
                return
            pending = [s for s in SUBJECTS if s not in completed and s not in state['held']]
            write_state(state, pending_subjects=pending, completed_subjects=sorted(completed))
            if not pending:
                write_state(state, phase='downstream_complete' if not state['held'] else 'completed_with_held_subjects', completed_utc=r.now())
                return
            clean_orphan_displays()
            for old_batch in list(state.get('cleanup_warnings', {})):
                try:
                    cleanup(old_batch)
                    del state['cleanup_warnings'][old_batch]
                except Exception as exc:
                    state['cleanup_warnings'][old_batch] = str(exc)
            workers = worker_budget(psutil.virtual_memory().available)
            if workers < 2:
                write_state(state, phase='waiting_for_memory')
                time.sleep(15)
                continue
            if r.sha(RUNNER) != expected_sha:
                raise RuntimeError('Pinned downstream adapter changed')
            subjects = pending[:2]
            attempt = max(state['attempts'].get(s, 0) for s in subjects) + 1
            batch = 'all_' + '_'.join(subjects) + '_20261128_a' + str(attempt)
            if (LOGS / batch).exists() or (r.STORAGE / 'downstream' / batch).exists():
                raise RuntimeError('Unexpected existing attempt requires inspection: ' + batch)
            command = [sys.executable, '-X', 'utf8', '-u', str(RUNNER), '--subjects', *subjects,
                '--batch', batch, '--conn-workers', str(workers), '--io-workers', '4', '--hrf-workers', str(workers), '--execute']
            # Persist intent before launch. Crash between launch/state is caught
            # by the existing batch guard rather than starting overlapping work.
            write_state(state, phase='dispatching', next_batch=batch, next_subjects=subjects)
            with (RUN / (batch + '.log')).open('x', encoding='utf-8') as stream:
                child = subprocess.Popen(command, cwd=r.ROOT, stdout=stream, stderr=subprocess.STDOUT, creationflags=NO_WINDOW)
            active = dict(batch=batch, subjects=subjects, process=process_identity(child.pid), started_utc=r.now(), workers=workers)
            for subject in subjects:
                state['attempts'][subject] = attempt
            write_state(state, active=active, phase='processing')
    finally:
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)
        lock.close()


if __name__ == '__main__':
    main()
