# One authoritative analysis notebook

Open **[Manuscript_Analysis.ipynb](Manuscript_Analysis.ipynb)**. It is executed, with
printed group results, regenerated figures and a numerical audit of the final
paper and supplement. No alternative notebook is an active analysis entry point.

The notebook reconstructs participation, roles and information summaries from
frozen TMS pairwise atoms, then reruns every reported group inference. It checks
original saved extraction for agreement but does not copy its p values.
All contrasts preserve participant pairing. The chosen maximum-t families,
age/sex and coverage/lag checks remain; no FD covariate is added.

To execute with the local ignored inputs present:

```powershell
python -m pip install -r requirements-notebook.txt
python setup/run_manuscript_notebook.py
```

The runner uses a fresh kernel in the invoking Python environment, stops on failed
assertions and retains actual outputs. It does not launch Docker, MATLAB or imaging
preprocessing. Reproduction elsewhere first requires the inputs described in
[REPRODUCIBILITY.md](../docs/REPRODUCIBILITY.md).

The final audit prints numerical-claim to evidence-ID mappings and checks all four
Word tables cell by cell. Estimates are calculated, settings are labeled, and
cited numbers are identified as external literature. The Word builder reads only
the notebook's exported tables and figures. Fingerprints reject changed notebook
code, inputs or exports until rerun.

Publication outputs in this notebook are the deliberate exception to the policy
against committing generated study data. Raw data, individual tables, arrays and
complete execution manifests remain ignored under `data/` and `output/`.
Earlier project notebooks are preserved in `archive/notebooks_20261130/`.

To rebuild edited manuscript text or table selections during execution, add
`--rebuild-documents --document-python PATH` to the runner command, supplying the
bundled document-runtime Python executable. Analysis and figure cells finish first;
the Word documents are then rebuilt and numerically audited in the same run.
