"""Run reviewed ds001927 scans through unchanged CONN/parcellation/rsHRF helpers.

An isolated E: batch permits denoising to overlap the existing fMRIPrep queue.
This adapter enforces the external per-run motion/NSS gate and an explicit
visual-review receipt. MATLAB execution copies change only paths/worker counts.
PID/group inference remains blocked until common coverage and signal release.
"""
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

for _name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import h5py
import nibabel as nib
import numpy as np
import pandas as pd
import yaml
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "reruns/ds001927_20261126/pipeline"
PROV = ROOT / "PROVENANCE/ds001927_preprocessing_20261126"
STORAGE = Path("E:/data/TMS_GWT/ds001927_20261126")
DERIV = STORAGE / "derivatives/fmriprep_23_2_1"
MATLAB = Path("C:/Program Files/MATLAB/R2025a/bin/matlab.exe")
DATASET = "ds001927"
SITES = ("ctr", "fro", "occ")
TASKS = ("restpre", "restpost")


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2), encoding="utf-8")
    temporary.replace(path)


def load_module(name, relative):
    spec = importlib.util.spec_from_file_location(name, STAGE / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def verify_production():
    manifest = json.loads((STAGE.parent / "stage_manifest.json").read_text())
    for entry in manifest["script_edits"]:
        if sha(STAGE / entry["file"]) != entry["staged_sha256"]:
            raise RuntimeError("Staged processing script changed: " + entry["file"])
    for name in manifest["unchanged_scripts"]:
        if sha(STAGE / name) != sha(ROOT / "pipeline" / name):
            raise RuntimeError("Production helper changed: " + name)
    registry = yaml.safe_load((STAGE / "configs/dataset_configs.yaml").read_text())
    if set(registry["datasets"]) != {DATASET}:
        raise RuntimeError("Dataset registry is not isolated")
    return {"unchanged_helpers": len(manifest["unchanged_scripts"]),
            "settings_only_scripts": len(manifest["script_edits"])}


def review_receipt(subject):
    if subject in ("s001", "s022"):
        path = PROV / "pilot_coverage_release.json"
        review = json.loads(path.read_text())
        if not review.get("pilot_denoising_for_signal_qc_allowed") or "sub-" + subject not in review["cohorts_reviewed"]:
            raise RuntimeError("Pilot denoising was not released")
        evidence = review["reviewed_file_sha256"]
    else:
        path = PROV / "anatomy_release" / ("sub-" + subject + ".json")
        review = json.loads(path.read_text())
        if review.get("subject") != subject or review.get("denoising_allowed") is not True:
            raise RuntimeError("Missing anatomical approval: " + subject)
        evidence = review["reviewed_file_sha256"]
    for name, digest in evidence.items():
        if sha(ROOT / name) != digest:
            raise RuntimeError("Reviewed evidence changed: " + name)
    return {"file": str(path), "sha256": sha(path)}


def qc_path(subject):
    if subject == "s001":
        return ROOT / "output/ds001927_pilot_qc_20261126/derivative_qc.json"
    if subject == "s022":
        return ROOT / "output/ds001927_pilot_qc_s022_20261126/derivative_qc.json"
    return ROOT / "output/ds001927_cohort_qc_20261126" / ("sub-" + subject) / "derivative_qc.json"


def validate_run(run, subject):
    if run["subject"] != "sub-" + subject or run["session"] not in SITES or run["task"] not in TASKS:
        raise ValueError("Invalid participant/site/time identity")
    if run.get("files_complete") is not True or run.get("file_errors"):
        raise ValueError("Incomplete run")
    motion = run["motion"]
    if run.get("run_motion_gate_pass") is not True or motion.get("motion_gate_pass") is not True:
        raise ValueError("Excluded motion run cannot enter CONN")
    if motion.get("input_errors") or motion.get("review_reasons") or not all(motion["motion_checks"].values()):
        raise ValueError("Unresolved motion review")
    trim = motion["trim_first_volumes"]
    if not isinstance(trim, int) or trim < 8 or 600 - trim != motion["n_retained_volumes"]:
        raise ValueError("Incorrect initial trim")
    if motion["first_retained_original_index"] != trim or motion["last_retained_original_index"] != 599:
        raise ValueError("Noncontiguous or altered window")
    if motion.get("interior_frames_removed") != 0 or motion.get("automatic_censoring_applied") is not False:
        raise ValueError("Interior censoring is forbidden")
    return trim


def selected_runs(subjects):
    records, receipts = [], []
    for subject in subjects:
        review = review_receipt(subject)
        path = qc_path(subject)
        qc = json.loads(path.read_text())
        if qc["policy_sha256"] != sha(PROV / "qc_policy.json") or not qc["six_run_files_complete"]:
            raise RuntimeError("Changed policy/incomplete files: " + subject)
        keys = [(r["session"], r["task"]) for r in qc["runs"]]
        if len(keys) != 6 or set(keys) != {(s, t) for s in SITES for t in TASKS}:
            raise RuntimeError("Incomplete or duplicate site/time design")
        receipts.append({"subject": subject, "qc_file": str(path), "qc_sha256": sha(path), "review": review})
        for run in qc["runs"]:
            if not run["run_motion_gate_pass"]:
                continue
            trim = validate_run(run, subject)
            files = {}
            for kind in ("bold", "confounds", "mask"):
                old = Path(run["files"][kind][0])
                relative = old.relative_to(Path(qc["derivatives"]))
                file = DERIV / relative
                if not file.is_file():
                    raise FileNotFoundError(file)
                files[kind] = str(file)
            if sha(files["confounds"]) != run["confounds_sha256"]:
                raise RuntimeError("Confounds changed since QC")
            img = nib.load(files["bold"])
            if img.shape != (97, 115, 97, 600) or not np.isclose(img.header.get_zooms()[3], 1.25):
                raise RuntimeError("Unexpected BOLD grid/TR/length")
            records.append({"subject": subject, "session": run["session"], "task": run["task"], "run": 1,
                            "func_file": files["bold"], "confounds_file": files["confounds"],
                            "mask_file": files["mask"], "trim_first": trim,
                            "expected_volumes": motion_count(run), "confounds_sha256": run["confounds_sha256"]})
    if not records:
        raise RuntimeError("No reviewed motion-passing scans")
    return records, receipts


def motion_count(run):
    return int(run["motion"]["n_retained_volumes"])


class ReviewedWindowGate:
    """Only the already validated exact identity can enter the production helper."""
    def __init__(self, scan):
        self.key = (scan["subject"], scan["session"], scan["task"])

    def get_status(self, subject, session, task):
        if (subject, session, task) != self.key:
            raise ValueError("QC identity mismatch")
        return "PASS"


def prepare_one(payload):
    scan, batch = payload
    batch = Path(batch)
    scratch = batch / "tmp"
    scratch.mkdir(exist_ok=True)
    tempfile.tempdir = str(scratch)
    module = load_module("ds001927_prepare", "scripts/preprocessing/01a_prepare_conn_inputs.py")
    handler = module.load_dataset_handler(DATASET, str(STAGE))
    handler.preprocessing["volumes_to_remove"] = scan["trim_first"]
    entry = module.prepare_scan(scan, handler, ReviewedWindowGate(scan), False, batch / "data/conn_input/ds001927")
    if entry is None or entry["n_volumes"] != scan["expected_volumes"] or entry["tr"] != 1.25:
        raise RuntimeError("Prepared window disagrees with explicit QC")
    motion = np.loadtxt(entry["motion_txt"])
    original = pd.read_csv(scan["confounds_file"], sep="\t").iloc[scan["trim_first"]:][module.MOTION_COLS].to_numpy()
    if not np.isfinite(original).all() or not np.allclose(motion, original, atol=5.1e-9, rtol=0):
        raise RuntimeError("Motion bridge changed or filled input samples")
    return entry


def parcellate_one(payload):
    entry, batch = payload
    batch = Path(batch)
    module = load_module("ds001927_parcellate", "scripts/preprocessing/01c_parcellate_conn_output.py")
    handler = module.load_dataset_handler(DATASET, str(STAGE))
    return module.parcellate_one_scan(entry, handler, module.load_canonical_atlas(),
               batch / "results/timeseries_intermediate/ds001927", batch / "results/timeseries", True, True)


def runtime_copy(kind, workers, batch, logdir):
    filename = "step01b_conn_denoise.m" if kind == "conn" else "step02_hrf_deconvolution_matlab.m"
    source = STAGE / "scripts/preprocessing" / filename
    original = source.read_bytes()
    worker = re.search(rb"N_WORKERS = \d+;", original)
    replacements = [(worker.group(), ("N_WORKERS = %d;" % workers).encode())]
    if kind == "conn":
        replacements += [(("project_dir = '" + str(STAGE) + "';").encode(), ("project_dir = '" + batch.as_posix() + "';").encode()),
                         (b"spm_dir     = fullfile(project_dir, 'tools', 'spm12', 'spm');",
                          ("spm_dir     = '" + (STAGE / "tools/spm12/spm").as_posix() + "';").encode())]
    else:
        replacements += [(b"ts_dir = fullfile(project_dir, 'results', 'timeseries');",
                           ("ts_dir = '" + (batch / "results/timeseries").as_posix() + "';").encode())]
    content = original
    for old, new in replacements:
        if content.count(old) != 1:
            raise RuntimeError("Ambiguous runtime setting replacement")
        content = content.replace(old, new)
    reconstructed = content
    for old, new in reversed(replacements):
        reconstructed = reconstructed.replace(new, old, 1)
    if reconstructed != original:
        raise RuntimeError("Unexpected numerical change in execution copy")
    target = logdir / (kind + "_runtime.m")
    target.write_bytes(content)
    save(logdir / (kind + "_source.json"), {"source": str(source), "source_sha256": sha(source),
         "runtime": str(target), "runtime_sha256": sha(target), "workers": workers,
         "changes": "Execution paths and worker count only; unchanged numerical processing"})
    return target


def validate_conn_grid(img, reference, n_volumes):
    """CONN resamples to its analysis grid; anatomical space is not array shape."""
    if img.shape != (*reference.shape, n_volumes):
        raise RuntimeError("CONN output dimensions differ from its saved analysis grid/window")
    if not np.allclose(img.affine, reference.affine, rtol=0, atol=1e-5):
        raise RuntimeError("CONN output affine differs from its saved analysis grid")


def validate_conn_outputs(entries, batch):
    project = batch / "results/timeseries_intermediate/ds001927/conn_project/conn_ds001927.mat"
    setup = loadmat(project, simplify_cells=True)["CONN_x"]["Setup"]
    if int(setup["spatialresolution"]) != 1 or int(setup["nsubjects"]) != len(entries):
        raise RuntimeError("Unexpected CONN analysis-space mode/scan count")
    if not np.allclose(np.atleast_1d(setup["RT"]), 1.25, rtol=0, atol=1e-8):
        raise RuntimeError("CONN project TR differs from the acquisition")
    if not np.array_equal(np.atleast_1d(setup["nscans"]), [e["n_volumes"] for e in entries]):
        raise RuntimeError("CONN project retained windows differ from the manifest")
    volume = setup["spatialresolutionvolume"]
    reference_path = Path(volume["fname"])
    expected_reference = Path("C:/Users/YousefiP/software/conn25b/conn/utils/surf/mask.volume.brainmask.nii")
    if reference_path.resolve() != expected_reference.resolve():
        raise RuntimeError("Unexpected CONN analysis reference")
    reference = nib.load(reference_path)
    # SPM's matrix uses one-based voxel coordinates; nibabel uses zero-based.
    one_based = np.eye(4)
    one_based[:3, 3] = 1
    if tuple(volume["dim"]) != reference.shape or not np.allclose(
            np.asarray(volume["mat"]) @ one_based, reference.affine, rtol=0, atol=1e-5):
        raise RuntimeError("Saved CONN reference geometry changed")
    functionals = np.atleast_1d(setup["functional"])
    if len(entries) == 1:
        functionals = [functionals]
    if len(functionals) != len(entries):
        raise RuntimeError("CONN functional identities missing")
    rows = []
    for entry, functional in zip(entries, functionals):
        if Path(str(functional[0])).resolve() != Path(entry["bold_trimmed"]).resolve():
            raise RuntimeError("CONN functional identity/order differs from the manifest")
        path = batch / "results/timeseries_intermediate/ds001927" / (entry["scan_id"] + "_conn_cleaned.nii")
        direct = Path(entry["bold_trimmed"]).with_name("dbold_trimmed.nii")
        img = nib.load(path)
        validate_conn_grid(img, reference, entry["n_volumes"])
        digest = sha(path)
        if digest != sha(direct):
            raise RuntimeError("Cleaned output differs from this scan's direct CONN export")
        nonzero = 0
        for start in range(0, entry["n_volumes"], 32):
            data = np.asanyarray(img.dataobj[..., start:start + 32])
            if not np.isfinite(data).all():
                raise RuntimeError("Nonfinite CONN output payload")
            nonzero += int(np.count_nonzero(data))
        if not nonzero:
            raise RuntimeError("Empty CONN output")
        rows.append({"scan_id": entry["scan_id"], "shape": list(img.shape),
                     "sha256": digest, "finite_payload": True, "nonzero_values": nonzero,
                     "matches_direct_denoised_export": True})
    return {"project_sha256": sha(project), "analysis_reference": str(reference_path),
            "reference_sha256": sha(reference_path), "reference_shape": list(reference.shape),
            "reference_affine": reference.affine.tolist(), "tr_s_from_project": 1.25,
            "note": "CONN export has a different sampling grid; canonical NLin2009cAsym atlas is retained and the production masker resamples labels by world coordinates.",
            "runs": rows}


def validate_signals(entries, batch, deconvolved=False):
    rows = []
    for entry in entries:
        prefix = "dataset-ds001927_" + entry["scan_id"]
        path = batch / "results/timeseries" / (prefix + "_timeseries.npy")
        data = np.load(path)
        if data.shape != (entry["n_volumes"], 454) or not np.isfinite(data).all():
            raise RuntimeError("Invalid parcellated time series: " + entry["scan_id"])
        valid = data.std(axis=0, ddof=1) >= 1e-10
        row = {"scan_id": entry["scan_id"], "shape": list(data.shape), "timeseries_sha256": sha(path),
               "constant_regions_one_based": (np.flatnonzero(~valid) + 1).tolist(),
               "analysis_release": False}
        meta = yaml.safe_load(path.with_name(prefix + "_timeseries_metadata.yaml").read_text())
        for key, value in {"tr": 1.25, "bandpass": [0.008, 0.09], "global_signal_regression": False,
                           "art_spike_regressors": False, "dataset": DATASET}.items():
            if meta.get(key) != value:
                raise RuntimeError("Incorrect saved denoising metadata: " + key)
        if deconvolved:
            dpath = path.with_name(prefix + "_timeseries_deconv.npy")
            output = np.load(dpath)
            if output.shape != data.shape or not np.isfinite(output).all() or not valid.any():
                raise RuntimeError("Invalid deconvolution output")
            z = (data[:, valid] - data[:, valid].mean(axis=0)) / data[:, valid].std(axis=0, ddof=1)
            if np.allclose(output, data) or np.allclose(output[:, valid], z):
                raise RuntimeError("Deconvolution is only a copy or z-score")
            if np.any(output[:, ~valid] != 0) or np.any(output[:, valid].std(axis=0) == 0):
                raise RuntimeError("Deconvolution variance/support mismatch")
            hmeta = yaml.safe_load(path.with_name(prefix + "_timeseries_deconv_metadata.yaml").read_text())
            for key, value in {"tr": 1.25, "basis_order": 3, "thr": 1, "hrf_len_s": 24, "wiener_max_iter": 50}.items():
                if hmeta.get(key) != value:
                    raise RuntimeError("Incorrect rsHRF metadata: " + key)
            with h5py.File(path.with_name(prefix + "_hrf.mat")) as h:
                if not np.isclose(h["para"]["TR"][0, 0], 1.25):
                    raise RuntimeError("Incorrect rsHRF TR")
                params = h["PARA"][:].T
                hrfs = h["hrfa"][:].T
                if params.shape != (3, 454) or hrfs.shape[1] != 454 or not np.isfinite(params).all() or not np.isfinite(hrfs).all():
                    raise RuntimeError("Invalid HRF estimates")
                dt = 1.25 / 3
                expected_lags = np.arange(int(4 / dt), int(8 / dt) + 1)
                if not np.array_equal(h["para"]["lag"][:].ravel(), expected_lags):
                    raise RuntimeError("Incorrect TR-dependent onset lag grid")
            row.update(deconv_sha256=sha(dpath), rmse_vs_zscore=float(np.sqrt(np.mean((output[:, valid] - z)**2))),
                       ttp_range_s=[float(params[1, valid].min()), float(params[1, valid].max())])
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subjects", nargs="+", required=True)
    parser.add_argument("--batch", required=True)
    parser.add_argument("--conn-workers", type=int, default=6)
    parser.add_argument("--io-workers", type=int, default=2)
    parser.add_argument("--hrf-workers", type=int, default=6)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--resume-after-conn", action="store_true",
                        help="Recover only the reviewed output-grid guard failure after successful CONN")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-z0-9_]+", args.batch) or len(set(args.subjects)) != len(args.subjects):
        raise ValueError("Invalid batch/duplicate participant")
    if any(not re.fullmatch(r"s0(?:0[1-9]|1[0-9]|2[0-3])", s) for s in args.subjects):
        raise ValueError("Invalid ds001927 participant")
    if not 1 <= args.conn_workers <= 16 or not 1 <= args.io_workers <= 4 or not 1 <= args.hrf_workers <= 16:
        raise ValueError("Worker budget outside reviewed limits")
    verified = verify_production()
    scans, receipts = selected_runs(args.subjects)
    batch = STORAGE / "downstream" / args.batch
    batch.resolve().relative_to((STORAGE / "downstream").resolve())
    logdir = ROOT / "logs/ds001927_downstream_20261127" / args.batch
    description = {"subjects": args.subjects, "n_scans": len(scans), "batch": str(batch),
                   "conn_workers": args.conn_workers, "io_workers": args.io_workers,
                   "hrf_workers": args.hrf_workers, "production_verification": verified,
                   "qc_reviews": receipts, "analysis_release": False, "pid_started": False}
    print(json.dumps(description), flush=True)
    if not args.execute:
        return
    if (batch.exists() or logdir.exists()) and not args.resume_after_conn:
        raise RuntimeError("Existing batch preserved; inspect before any retry")
    required_gib = 100 if args.resume_after_conn else 100 + 12 * len(scans)
    if shutil.disk_usage(STORAGE).free < required_gib * 1024**3:
        raise RuntimeError("Insufficient free storage for isolated batch plus reserve")
    for scan in scans:
        prefix = "dataset-ds001927_sub-" + scan["subject"] + "_ses-" + scan["session"] + "_task-" + scan["task"] + "_run-1"
        if list((STAGE / "results/timeseries").glob(prefix + "*")):
            raise RuntimeError("Existing final scan outputs preserved: " + prefix)
    if args.resume_after_conn:
        state = json.loads((logdir / "status.json").read_text())
        if state.get("phase") != "failed" or state.get("error") != "RuntimeError: CONN output grid/length mismatch":
            raise RuntimeError("This recovery only supports the audited CONN grid guard failure")
        if state["subjects"] != args.subjects or state["qc_reviews"] != receipts:
            raise RuntimeError("Recovery identities/reviews changed")
        if json.loads((logdir / "input_plan.json").read_text()) != scans:
            raise RuntimeError("Recovery input windows changed")
        if json.loads((logdir / "conn_receipt.json").read_text())["exit_code"] != 0:
            raise RuntimeError("CONN did not exit successfully")
        source = json.loads((logdir / "conn_source.json").read_text())
        if sha(source["source"]) != source["source_sha256"] or sha(source["runtime"]) != source["runtime_sha256"]:
            raise RuntimeError("Completed CONN source/runtime changed")
        manifest = json.loads((logdir / "manifest.json").read_text())
        if manifest != json.loads((batch / "data/conn_input/ds001927/manifest.json").read_text()):
            raise RuntimeError("Completed CONN manifest changed")
        if any((batch / "results/timeseries").iterdir()):
            raise RuntimeError("Existing downstream outputs require separate review")
        entries = manifest["scans"]
        validation = validate_conn_outputs(entries, batch)
        save(logdir / "conn_output_validation.json", validation)
        with (logdir / "status_before_conn_grid_recovery_20261128.json").open("x", encoding="utf-8") as stream:
            json.dump(state, stream, indent=2)
        recovery = {"recovered_utc": now(), "adapter_sha256": sha(Path(__file__)),
                    "old_error": state["error"], "resumes_at": "parcellate",
                    "conn_validation_sha256": sha(logdir / "conn_output_validation.json"),
                    "reason": "Validate exported geometry against saved CONN analysis grid, not the fMRIPrep array dimensions"}
        save(PROV / ("downstream_" + args.batch + "_grid_recovery_20261128.json"), recovery)
        state.update(recovery=recovery, updated_utc=now())
        state.pop("error", None)
    else:
        for relative in ("data/conn_input/ds001927", "results/timeseries", "tmp"):
            (batch / relative).mkdir(parents=True, exist_ok=False)
        logdir.mkdir(parents=True, exist_ok=False)
        state = dict(description, created_utc=now(), phase="preparing", updated_utc=now())
        save(logdir / "status.json", state)
        save(logdir / "input_plan.json", scans)
        save(PROV / ("downstream_" + args.batch + ".json"), dict(description, logdir=str(logdir), created_utc=now(),
             adapter_sha256=sha(Path(__file__)), scope="Denoising/deconvolution only; inference remains gated"))
    env = dict(os.environ, TEMP=str(batch / "tmp"), TMP=str(batch / "tmp"))
    try:
        if not args.resume_after_conn:
            with ProcessPoolExecutor(max_workers=args.io_workers) as pool:
                entries = list(pool.map(prepare_one, [(s, str(batch)) for s in scans]))
            entries.sort(key=lambda e: e["scan_id"])
            save(batch / "data/conn_input/ds001927/manifest.json", {"dataset": DATASET, "scans": entries})
            save(logdir / "manifest.json", {"dataset": DATASET, "scans": entries})
        for stage in (("parcellate", "hrf") if args.resume_after_conn else ("conn", "parcellate", "hrf")):
            state.update(phase=stage, updated_utc=now())
            save(logdir / "status.json", state)
            print(now(), "Starting", stage, flush=True)
            if stage == "parcellate":
                with ProcessPoolExecutor(max_workers=args.io_workers) as pool:
                    list(pool.map(parcellate_one, [(e, str(batch)) for e in entries]))
                save(logdir / "timeseries_validation.json", validate_signals(entries, batch))
                continue
            runtime = runtime_copy(stage, args.conn_workers if stage == "conn" else args.hrf_workers, batch, logdir)
            command = [str(MATLAB), "-nosplash", "-nodesktop", "-singleCompThread", "-batch",
                       "addpath('" + (STAGE / "scripts/preprocessing").as_posix() + "'); run('" + runtime.as_posix() + "');"]
            started = now()
            with (logdir / (stage + ".log")).open("w", encoding="utf-8") as stream:
                result = subprocess.run(command, cwd=batch, env=env, stdout=stream, stderr=subprocess.STDOUT,
                                        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            save(logdir / (stage + "_receipt.json"), {"started_utc": started, "finished_utc": now(),
                 "command": command, "exit_code": result.returncode})
            if result.returncode != 0:
                raise RuntimeError(stage + " failed; inspect saved log")
            if stage == "conn":
                save(logdir / "conn_output_validation.json", validate_conn_outputs(entries, batch))
        validation = validate_signals(entries, batch, deconvolved=True)
        save(logdir / "hrf_validation.json", validation)
        promoted = []
        for file in (batch / "results/timeseries").iterdir():
            if not file.name.startswith("dataset-ds001927_"):
                continue
            target = STAGE / "results/timeseries" / file.name
            with file.open("rb") as src, target.open("xb") as dest:
                shutil.copyfileobj(src, dest)
            if sha(file) != sha(target):
                raise RuntimeError("Promotion checksum mismatch")
            promoted.append({"path": str(target), "sha256": sha(target)})
        save(logdir / "promoted_outputs.json", promoted)
        state.update(phase="deconvolution_complete_awaiting_common_coverage_release", completed_utc=now(),
                     updated_utc=now(), completed_scans=len(entries), promoted_files=len(promoted))
        save(logdir / "status.json", state)
    except BaseException as exc:
        state.update(phase="failed", error=type(exc).__name__ + ": " + str(exc), updated_utc=now())
        save(logdir / "status.json", state)
        raise


if __name__ == "__main__":
    main()
