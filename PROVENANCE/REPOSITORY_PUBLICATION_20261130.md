# Public repository cleanup on 30 November 2026

The public working tree now has one current manuscript directory. Reviewed Word
files and figures are copied byte-for-byte from the local focused revision;
Markdown reading copies are extracted from Word. No scientific results changed.

Generated data tables, dashboards, data ZIPs, run/QC receipts and superseded
manuscript builds are removed from Git tracking and covered by ignore rules.
Their local copies are retained. Git history is preserved. The former executed
notebook is backed up locally before outputs are cleared from its tracked copy.

Code changes for this cleanup are confined to publication infrastructure:

- A Git-index publication checker and a data-free manuscript export helper.
- A current citation-library fallback in the Word builder so citation metadata
  does not depend on an excluded historical manuscript directory.
- Synthetic QC input and temporary runtime-script fixtures for downstream tests;
  test scratch directories are created explicitly for a fresh checkout.
- Documentation, dependency pins and CRLF-aware whitespace checking that preserves
  provenance hashes rather than normalizing existing scientific source files.

No production preprocessing, estimator, participant exclusion, statistical family,
or result calculation is modified or rerun. The original psychedelic and HCP
analysis cohorts remain frozen read-only inputs.
