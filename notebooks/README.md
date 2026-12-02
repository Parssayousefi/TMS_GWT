# Authoritative Analysis Notebook (R)

Open **[Manuscript_Analysis.ipynb](Manuscript_Analysis.ipynb)**. It is a clean,
peer-review-ready **R** notebook structured to mirror `manuscript/Manuscript.docx`
and `manuscript/Supplement.docx`, with plain-language explanations before every code
cell and all reported statistics, tables, and figures computed transparently from the
frozen scan-level inputs.

## What the notebook does

- Verifies participant eligibility ($N = 21$ paired frontal/control participants),
  demographics, and motion screening thresholds from per-scan QC records.
- Checks the frozen 347-region common spatial graph, 169-region HCP synergistic global
  workspace mask, and baseline TMS workspace correspondence.
- Reconstructs within-workspace synergy/redundancy participation coefficient ranks and
  gateway/broadcaster/tie counts directly from regional participation coefficients and
  verifies exact agreement with saved scan summaries and the MATLAB `PhiIDFull` parity
  receipt.
- Computes every primary, full eight-network, subcortical sub-structure (`Thalamus`,
  `Striatum`, `Hippocampus`, `Amygdala`, `Globus pallidus`), and sensitivity inferential
  family using exact $2^{21}$ participant sign-flip `max-|t|` tests, Freedman–Lane
  age/sex adjustment, exact Wilcoxon signed-rank `max-|Z|`, and leave-one-out
  sensitivity excluding `s011` ($N = 20$).
- Exports the five formatted tables (`Table 1` and `Tables S1–S4` in
  `manuscript_tables.json`) and renders Figures 1 and 2 at 400 dpi (`.png`, `.pdf`,
  `.tiff`).

## Required R packages

```r
install.packages(c("jsonlite", "dplyr", "tidyr", "ggplot2", "patchwork", "knitr", "IRkernel"))
IRkernel::installspec(user = TRUE)
```

## Executing on the data machine

With the local ignored inputs present under `data/`, `output/`, and `PROVENANCE/`,
execute the notebook in a fresh R kernel and verify all five Word tables via:

```powershell
python -m pip install -r requirements-notebook.txt
python setup/run_manuscript_notebook.py
```

To also rebuild `manuscript/Manuscript.docx`, `manuscript/Supplement.docx`, and
updated figure exports from the notebook's outputs before running the table check,
pass `--rebuild-documents --document-python PATH`.
