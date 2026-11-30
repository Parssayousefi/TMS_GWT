# Data and Git publication

The public branch contains code, settings, analysis plans, written reports and the
current manuscript figures. Raw recordings and participant-level analysis tables
are stored locally and must not be committed.

## Excluded from Git

- `data/`, `pipeline/data/`, imaging derivatives, time series and PID matrices.
- `output/`, `outputs/`, `reruns/`, logs, work directories and caches.
- CSV/TSV data tables, spreadsheets, databases and compressed data archives.
- Generated dashboards, historical notebook outputs, scan-level QC receipts and run queues.
- Dated manuscript builds, reviewer scratch work and complete submission packages
  that contain supplementary participant tables.
- Credentials, private keys, local application configuration and software licences.

The small frozen HCP **group reference mask and gradient**, and the atlas-to-network
label table, are explicit reference-resource exceptions. They are needed to define
the analysis graph and contain no individual imaging or psychedelic cohort data.
Manuscript figures and reported aggregate estimates are publication outputs.
The single executed `notebooks/Manuscript_Analysis.ipynb` is also a publication
output: it retains aggregate tables, the existing anonymous manuscript figures,
and a numerical evidence audit. It never prints participant-level data tables.
Underlying data and complete execution manifests remain ignored. Older notebooks
and manuscript drafts are preserved in the ignored `archive/` folder.

## Before pushing

Stage the intended code and publication files, then run:

```powershell
python setup/check_public_repository.py
git diff --cached --stat
```

The check examines the Git index for ignored files, credential patterns, embedded
workbooks, unauthorized notebook outputs and files larger than 10 MiB. It prints file names and
issue types without printing potential credentials. Do not use `git add -f` to
bypass the data exclusions.

`.gitignore` does not automatically remove previously tracked files. The cleanup
on 30 November 2026 removes older generated tables, dashboards and data ZIPs from
the current branch using index-only removals; local copies are retained. Existing
Git history is preserved and can still contain earlier public-dataset summary
exports. This cleanup is not a history purge.

Download source imaging from its original repository when reproducing analyses.
The ds001927 release used here is
[OpenNeuro version 2.1.0](https://doi.org/10.18112/openneuro.ds001927.v2.1.0).
