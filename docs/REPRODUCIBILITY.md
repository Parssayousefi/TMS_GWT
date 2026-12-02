# Reproducing the ds001927 report

The public repository contains the analysis and reporting code, fixed group
references, dated plans and the current manuscript. Imaging, individual scalar
outputs, QC receipts and local submission data are deliberately excluded.

## Environment

The production run used Windows, Python 3.9.23 (`gwt` environment), Docker with
fMRIPrep 23.2.1, MATLAB R2025a, CONN 25b, SPM12 and rsHRF MATLAB v2.5 for ds001927.
The pinned Python dependencies for the data-independent tests are in
`requirements-tests.txt`; broader environment records are in `PROVENANCE/` and
`pipeline/requirements_publication.txt`. MATLAB and other third-party tools must
be installed separately. The study adapters contain machine-specific paths;
configure those paths for the reproduction host before execution.

## Processing and analysis order

The exact input release is
[OpenNeuro ds001927 version 2.1.0](https://doi.org/10.18112/openneuro.ds001927.v2.1.0).
The downloader is `setup/download_ds001927.py`. The
[preprocessing plan](DS001927_PREPROCESSING_PLAN_20261126.md) and
[coverage review](DS001927_COVERAGE_REVIEW_20261126.md) describe input handling.

1. Download and verify the pinned imaging release locally.
2. Run fMRIPrep and review anatomy/registration using the ds001927 pilot/cohort
   adapters. Complete the per-participant review receipts before downstream work.
3. `run_ds001927_cohort_supervisor.py` coordinates reviewed CONN denoising,
   parcellation and deconvolution through `run_ds001927_downstream.py`.
4. `run_ds001927_pid.py` validates released signals, freezes common coverage and
   estimates the PID endpoints and declared sensitivities.
5. Execute **`notebooks/Manuscript_Analysis.ipynb`**, the only authoritative
   publication analysis workflow, using `python setup/run_manuscript_notebook.py`.
   It reconstructs all reported endpoints from the frozen TMS atoms and reruns
   the paired group tests, focused and broader families, age/sex and coverage/lag
   sensitivities, motion descriptions, baseline Dice and figure/table generation.
6. The notebook checks the saved extraction, independently recalculates the
   MATLAB/Python validation discrepancy, and audits the final Word files against
   its calculated values. Every numerical paragraph is mapped to evidence IDs;
   all five tables must match exactly. Settings and external literature numbers
   are explicitly distinguished from estimates calculated here.

Install `requirements-notebook.txt` in the scientific Python environment before
execution. The runner uses that environment in a fresh kernel and retains actual
outputs. Original analysis scripts remain as dated provenance and tested helper
implementations; their standalone outputs are not competing publication results.
The notebook does not rerun imaging preprocessing, MATLAB or any reference cohort.

Adapters enforce source hashes, review gates and output-directory checks. Some
analyses intentionally refuse to overwrite a completed output directory. A new
execution requires a deliberately configured new output location and its own
provenance; simply running all scripts over this completed workspace is not a
supported reproduction shortcut.

The original endpoints and analysis history are documented in the
[site-comparison plan](DS001927_SITE_COMPARISON_PLAN_20261126.md),
[role analysis report](DS001927_PID_WORKSPACE_RESULTS_20261129.md) and
[focused follow-up](DS001927_FOCUSED_FOLLOWUP_20261130.md).

## Public manuscript

`manuscript/Manuscript.docx` and `manuscript/Supplement.docx` are the only final
Word files. Figures and extracted Markdown are readable without downloading data.
Older versions are physically archived under ignored `archive/`; local build work
and QA are in `output/manuscript_build/`. The export script never copies participant
tables or ZIP archives into the public manuscript folder.

Rebuilding the analysis requires ignored atoms, per-scan QC, demographics and the
coverage freeze. The executed notebook stores aggregate tables/figures, a numeric
evidence catalogue and hashes under `output/manuscript_notebook/`. The Word builder
reads these tables and figures only; it no longer supplies hard-coded statistics.
It rejects changed inputs or notebook code until re-execution. Editable prose and
the citation library live in `manuscript/source/`. After prose or publication-table
edits, execute the notebook with `--rebuild-documents --document-python PATH`, where
PATH is the bundled document-runtime Python executable. The runner recalculates
analysis exports, fingerprints a build checkpoint, rebuilds/exports the Word files,
and then audits them before writing a final PASS. A build checkpoint alone is not
a successful publication audit. This ordering keeps the notebook authoritative
without requiring old document contents to match newly selected table rows.

`setup/build_ds001927_manuscript_documents.py` accepts `TMS_MANUSCRIPT_OUT`.
Word layout is checked using the render/rasterization helpers when content or
layout changes. The full submission package, including Supplementary Data 1,
remains local. Renaming the final files did not change their Word contents.

## Checks without study data

```powershell
python -m pip install -r requirements-tests.txt
python -m unittest discover -s setup -p "test_ds001927*.py" -q
python setup/check_public_repository.py
```

These tests use synthetic fixtures and do not launch imaging pipelines, MATLAB,
or Docker. Other historical/integration tests may require local data or software.
The repository checker examines the Git index, so stage changes before using it
as a publication check. See the [data policy](DATA_POLICY.md).
