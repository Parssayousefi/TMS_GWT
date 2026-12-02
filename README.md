# TMS and the synergistic global workspace

Code, executed R analysis notebook, and manuscript for an integrated information
decomposition (ΦID) study of resting-state fMRI before and after repetitive
transcranial magnetic stimulation (**Castrillon et al., OpenNeuro ds001927**,
$N = 21$ healthy participants with paired frontal, occipital, and active
temporoparietal control sessions), following the exact workspace and role
definitions of **Luppi et al. (2022, 2024)** and **Yousefi et al. (2026)**.

## Start here

- **[Read the manuscript](manuscript/manuscript.md)** (*Cortico-subcortical redistribution of global workspace roles after frontal magnetic stimulation*).
- **[Final Word manuscript](manuscript/Manuscript.docx)** and **[Word supplement](manuscript/Supplement.docx)**.
- **[Executed R analysis notebook](notebooks/Manuscript_Analysis.ipynb)** — the single authoritative numerical source for every statistic, sensitivity check, table (`Table 1`, `Tables S1–S4`), and figure (`Figures 1–2`).
- **[Supplement](manuscript/supplement.md)** and **[review response](manuscript/Response_to_Reviewer.txt)**.
- **[Reproduction guide](docs/REPRODUCIBILITY.md)** and **[data policy](docs/DATA_POLICY.md)**.

## Core findings

- **Reciprocal cortico-subcortical role switches after frontal 1 Hz rTMS:** Within the 169-region covered Human Connectome Project synergistic global workspace, frontal stimulation reduced **frontoparietal network (FPN) broadcasters** by **1.62 regions** (95% CI `[−2.77, −0.47]`, focused 4-role FWER `p = .021`) while reciprocally increasing **subcortical (SUB) broadcasters** by **5.10 regions** (`[+1.60, +8.59]`, 16-role FWER `p = .046`) and reducing **SUB gateways** by **4.95 regions** (`p = .046`), concentrated across **thalamic (+1.71)**, **striatal (+1.71)**, and **hippocampal (+1.29)** nuclei (`92.4%` of the subcortical broadcaster gain).
- **Unchanged whole-graph integration and storage:** Neither whole-graph revised integrated information ($\Phi_R$, FWER `p = .864`) nor information storage (FWER `p = .951`) differed between frontal and active control stimulation.
- **Contrast with classic psychedelics:** Unlike 5-HT₂A psychedelics (Yousefi et al., 2026), which expand FPN and DAN gateways alongside workspace-wide increases in synergy PC and redundancy PC, focal 1 Hz frontal rTMS leaves DAN and workspace-mean PCs unchanged, redistributing existing roles across fronto-striato-thalamic circuits.
- **Active-control contrast and `s011` sensitivity:** Full-sample ($N = 21$) parametric site contrasts are inconclusive (`FPN p = .429`; `SUB p = .882`) due to one high-leverage active-control responder (`s011`, modified robust `z = 5.4`, retained under pre-outcome QC). Leave-one-out sensitivity ($N = 20$) confirms within-frontal switches (`16-role FWER p ≤ .041`) and reveals site-specific FPN broadcaster reductions relative to both control (`−3.00`, 4-role `p = .010`, 16-role `p = .042`) and occipital (`−2.65`, 4-role `p = .041`) stimulation, corroborated on all $N = 21$ by exact Wilcoxon signed-rank tests.

## Repository layout

| Folder | Purpose |
| --- | --- |
| manuscript | Final paper, supplement, figures (`Figures 1–2`) and editable sources |
| notebooks | Executed R manuscript analysis notebook (`Manuscript_Analysis.ipynb`) |
| setup | Execution adapters, document builder/exporter, and test suites |
| pipeline | Production ΦID methods, settings, atlas labels and fixed HCP references |
| numit-phiid/numit | Information-decomposition and normalization code |
| docs | Methods, reproduction guide, data policy, and dated analysis records |
| PROVENANCE | Versioned plans, QC policy, and code-change notes |
| data, output, reruns, logs | Local data and generated artifacts, ignored by Git |

## Development checks

```powershell
python -m unittest discover -s setup -p "test_manuscript_notebook_support.py" -q
python setup/check_public_repository.py
```

Share [Parssayousefi/TMS_GWT](https://github.com/Parssayousefi/TMS_GWT) with collaborators.
