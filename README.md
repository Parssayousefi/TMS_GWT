# TMS and the global workspace

Code and the current manuscript for an exploratory information-decomposition
analysis of resting-state fMRI before and after transcranial magnetic stimulation.
The Brief Research Report uses **Castrillon et al., OpenNeuro ds001927**:
21 participants with paired frontal and active-control pre/post measurements.

## Start here

- **[Read the manuscript](manuscript/manuscript.md)**.
- **[Final Word manuscript](manuscript/Manuscript.docx)** and **[Word supplement](manuscript/Supplement.docx)**.
- **[Executed analysis notebook](notebooks/Manuscript_Analysis.ipynb)** — the single numerical source for the paper, with printed results and a manuscript-number audit.
- **[Supplement](manuscript/supplement.md)** and
  **[review response](manuscript/Response_to_Reviewer.txt)**.
- **[Reproduction guide](docs/REPRODUCIBILITY.md)** and **[data policy](docs/DATA_POLICY.md)**.

The manuscript folder contains one final paper and its supplement. Older drafts are preserved in an ignored archive outside that folder.
Author-specific declarations remain pending. Dated drafts and complete submission
packages containing participant tables stay local.

## Current finding

FPN workspace broadcaster counts decreased after frontal stimulation by **1.62
regions** (95% CI -2.77 to -0.47; focused four-role maximum-t **p=.021**).
The literature-motivated family comprises FPN/DAN gateways and broadcasters.
Age/sex adjustment retains the association; the frontal-minus-control contrast
remains uncertain (**p=.429**). Coverage and motion limitations remain; the
longer-lag estimate is negative but imprecise. The broader correction check is in
Supplementary Table S2.

This is an exploratory within-frontal finding. The original integration and storage
site contrasts were unsupported. It does not establish a stimulation-site-specific
effect or replication of the full psychedelic pattern. Analysis timing is explicit.

## Repository layout

| Folder | Purpose |
| --- | --- |
| manuscript | One final paper, supplement, figures and editable sources |
| setup | Execution adapters, analysis/report scripts and tests |
| pipeline | Production methods, settings, atlas labels and fixed group references |
| numit-phiid/numit | Information-decomposition and normalization code |
| docs | Methods, dated analysis plans and historical results |
| PROVENANCE | Versioned plans, environment records and code-change notes |
| notebooks | One executed manuscript analysis notebook with numerical traceability |
| data, output, reruns, logs | Local data and generated artifacts, ignored by Git |

Source imaging: [OpenNeuro ds001927 v2.1.0](https://doi.org/10.18112/openneuro.ds001927.v2.1.0).
Raw images, participant tables, PID matrices, data ZIPs, generated dashboards and
local QC receipts are excluded. The small HCP group mask/gradient and atlas labels
remain as fixed reference resources.

## Development checks

    python -m pip install -r requirements-tests.txt
    python -m unittest discover -s setup -p "test_ds001927*.py" -q
    python setup/check_public_repository.py

Tests use synthetic inputs. The publication checker verifies the Git index,
including data exclusions and the one permitted executed publication notebook. No imaging pipeline runs as part
of these checks. Full reproduction requires the data and software in the guide.

## Earlier datasets

Aachen (ds001832) and SUDMEX (ds003037) remain exploratory background.
They did not establish a shared replicated intervention effect.
The [FD-enforced reanalysis](docs/TMS_FD_REANALYSIS_20261126.md) supersedes early results.
Historical generated dashboards and superseded manuscript snapshots remain local.

The ds001927 record includes the
[original plan](docs/DS001927_SITE_COMPARISON_PLAN_20261126.md),
[role analysis](docs/DS001927_PID_WORKSPACE_RESULTS_20261129.md),
[focused follow-up](docs/DS001927_FOCUSED_FOLLOWUP_20261130.md), and
[age/sex sensitivity](docs/DS001927_AGE_SEX_RESULTS_20261130.md).

## Processing rules

1. Psychedelic and HCP results are frozen inputs. Never rerun those cohorts or
   write into the separate GWT project.
2. TMS uses the copied production methods. Only dataset-specific settings change;
   unavoidable code changes require a provenance note.
3. Enforce scan QC and production denoising. Current group models add no continuous
   FD covariate. Historical SUDMEX comparisons retain baseline-outcome adjustment.
4. Keep data and generated outputs outside Git. Do not force-add ignored files.

Share [Parssayousefi/TMS_GWT](https://github.com/Parssayousefi/TMS_GWT) with collaborators.
