# One final manuscript and one analysis notebook

At the user's request, the manuscript directory was physically consolidated and
the publication analysis was placed in one executed notebook. This is a reporting
and reproducibility change, not a new outcome search or a changed correction rule.

- Final files: `manuscript/Manuscript.docx` and `manuscript/Supplement.docx`.
  The reviewed Word bytes are unchanged. The main file is the Frontiers version.
- All 540 files from previous manuscript folders were preserved with verified
  SHA-256 hashes. The latest working build moved to ignored
  `output/manuscript_build/`; older drafts moved to ignored
  `archive/manuscript_versions_20261130/`.
- Earlier project notebooks and their available execution receipt moved unchanged
  to ignored `archive/notebooks_20261130/`. Their one-off generators now direct
  users to the canonical workflow. Historical reference checks use the archive path.
- `notebooks/Manuscript_Analysis.ipynb` reconstructs the six reported TMS
  coverage/lag variants from frozen pairwise atoms, checks saved scan summaries,
  recalculates the reported group tests, and regenerates every publication figure.
  The same 21 participants, fixed external HCP mask, paired contrasts, maximum-t
  families and declared sensitivities are retained. No continuous FD covariate,
  upstream imaging rerun or reference-cohort analysis was introduced.
- The notebook prints estimates, uncertainty, corrected p values, descriptive
  summaries, settings and numerical evidence IDs. A bounded paragraph audit and
  exact four-table comparison link the manuscript to those calculations. External
  literature numbers and bibliography are distinguished from calculated estimates.
- The Word table/figure adapters now consume the notebook exports. In particular,
  Supplementary Table S2 is no longer populated by hard-coded numerical literals.
  Editable prose remains in `manuscript/source/`; numerical consistency is enforced
  by the executed notebook audit. Presentation inputs may change for rebuilding,
  but publishing requires a new audit of the final files.
- One executed publication notebook is an explicit Git-policy exception. Its
  aggregate results, numerical audit and anonymous existing figures are retained;
  raw/participant tables, atoms, QC receipts and full manifests remain ignored.

Verification: original archive hashes, Word hashes, regenerated figure PNG hashes,
scan-role agreement, exact manuscript tables and numerical-claim audit; synthetic
ds001927 tests and the numeric-trace regression tests. The execution receipt is
local at `output/manuscript_notebook/completion.json`; the executed public notebook
retains its results and final PASS summary. No study data were deleted.
