# Proposed Manuscript Revision: Interpreting the Subcortical Role Shift

**Date:** 2 December 2026  
**Scope:** Editorial and interpretive guidance based on the existing 16-network-role (`B_F`, `B_C`) outputs in `notebooks/Manuscript_Analysis.ipynb`. No new inferential tests are claimed here; four follow-up checks are listed at the end to run when re-executing on the data machine.

---

## 1. What the audit revealed

In the 16-test within-frontal sensitivity family (8 networks × 2 roles, `primary50_lag1`, $N = 21$, 347-region / 169-workspace graph), the **only** network that crosses the 5% family-wise error threshold is the **subcortical (`SUB`) module** (52 of 169 workspace regions, or 30.8%):

| Outcome (Within-Frontal Post − Pre) | Mean change (regions) | Marginal 95% CI | Exact $p$ | 16-test FWER $p$ | % of network workspace |
| --- | ---: | --- | ---: | ---: | ---: |
| `SUB` gateways | −4.95 | [−8.32, −1.59] | .0058 | **.0460** | −9.52 pp (of 52) |
| `SUB` broadcasters | +5.10 | [+1.60, +8.59] | .0059 | **.0464** | +9.80 pp (of 52) |
| `FPN` broadcasters | −1.62 | [−2.77, −0.47] | .0116 | .0533 *(4-role: .021)* | −4.63 pp (of 35) |
| `FPN` gateways | +1.29 | [+0.09, +2.48] | .0459 | .2399 *(4-role: .100)* | +3.67 pp (of 35) |

Across all seven cortical networks combined, within-frontal broadcaster counts change by **−3.71 regions** (`FPN −1.62`, `DMN −0.90`, `VIS −0.76`, `VAN −0.38`, `DAN −0.10`, `SMN +0.05`, `LIM 0.00`) and gateway counts change by **+3.38 regions**. That cortical shift directly mirrors the subcortical shift (`−4.95` gateways / `+5.10` broadcasters).

In the **frontal-minus-control site contrast** across the same 16 outcomes, `SUB` is again the largest nominal shift (`gateways_SUB = −3.52`, 95% CI `[−9.00, +1.95]`, `p_exact = .204`, `p_fwer = .899`; `broadcasters_SUB = +3.76`, 95% CI `[−1.80, +9.32]`, `p_exact = .183`, `p_fwer = .882`), and—like FPN—does **not** establish stimulation-site specificity against the active control.

---

## 2. Why a peer reviewer will raise this immediately

Currently, neither the main text nor Supplementary Table S2 mentions the `SUB` rows from the 16-role family, even though the paper already relies on that family in Table S2 (`p = .053` for `FPN` broadcasters). Any reviewer who inspects Table S2 or the notebook will ask two sharp questions:

1. **Why omit the only FWER-significant outcome in the 16-test family?** Reporting `FPN` (`p = .053`) from the 16-test family while omitting `SUB` (`p = .046`) looks like selective reporting of an exploratory cortical hypothesis, even though the omission was unintentional.
2. **Is the FPN shift independent of subcortex?** Roles are defined by `rank(synergy_pc) − rank(redundancy_pc)` *across all 169 workspace regions jointly*. Because `SUB` makes up 31% of the workspace, a large subcortical move toward lower synergy-minus-redundancy rank mechanically pushes cortical regions upward in relative rank—shifting cortical networks *away* from broadcasters and *toward* gateways.

---

## 3. How this reframes the overall arc of the paper

Rather than weakening the paper, integrating the subcortical result gives it a **more honest, biologically coherent, and sharper scientific story**:

1. **From an FPN-isolated claim to a cortico-subcortical redistribution candidate.**  
   Instead of framing the finding as *"fewer FPN workspace broadcasters"* alone, the primary within-frontal pattern is a **cortico-subcortical redistribution**: subcortical workspace regions shift toward **broadcasting** (higher relative redundancy participation rank, +5.10 regions), while cortical association systems—led by FPN (−1.62 broadcasters) and DMN (−0.90)—shift correspondingly toward **gateway** status (lower broadcaster counts). Calling this out explicitly resolves the mechanical rank-coupling issue upfront.

2. **Stronger neurobiological link to fronto-striato-thalamic loops and Castrillón et al. (2020).**  
   Left dorsoanterior PFC (the frontal target, anchored in the salience network in Castrillón et al., 2020) is tightly coupled to cortico-striato-thalamic circuits, and the original DCM analysis reported widespread pathway uncoupling after frontal stimulation. A shift where subcortical structures (Tian scale-4 thalamus, basal ganglia, and medial temporal regions) take on relatively broader redundant dissemination while prefrontal control regions become less broadcaster-like is a concrete, testable circuit hypothesis—and provides a clearer contrast with classic psychedelics (Yousefi et al., 2026), where cortical FPN/DAN gateways increased alongside *workspace-wide* participation increases rather than a zero-sum cortical–subcortical trade-off.

3. **Appropriate epistemic restraint (still exploratory, still not site-specific).**  
   Three constraints keep the reframing scientifically disciplined:
   - **No site specificity:** Neither `SUB` (`p_fwer = .882 / .899`) nor `FPN` (`p_fwer = .429`) differentiates frontal from active temporoparietal control stimulation.
   - **Subcortical signal caveats:** Subcortical fMRI has lower temporal SNR, steeper susceptibility gradients, and heightened vulnerability to physiological/head-motion effects (mean FD dropped by −0.008 mm in the frontal session), and Tian scale-4 is treated as a single 54-region module in participation calculations.
   - **Exploratory status:** Both the 4-role FPN/DAN focus and the 16-role discovery of `SUB` arose after inspecting the data.

---

## 4. Concrete suggested revisions to the manuscript

- **Title & Abstract:** Consider whether to retain the focused FPN title (if keeping FPN as the literature-driven candidate while transparently reporting `SUB`) or broaden to *"Cortico-subcortical redistribution of global workspace roles after frontal magnetic stimulation"* (or similar). In the **Abstract**, add one sentence noting that across the full eight-network sensitivity family, subcortical regions showed the largest and only family-wise significant within-frontal shift (+5.10 broadcasters, `p = .046`; −4.95 gateways, `p = .046`), also unsupported against active control (`p = .882 / .899`).
- **Results (sensitivity paragraph & Supplementary Table S2):** Add the two `SUB` rows (`gateways_SUB` and `broadcasters_SUB` for within-frontal change, and optionally `SUB` for frontal−control) directly to **Table S2**, and summarize in the Results text that cortical broadcaster reductions (−3.71 total across cortex) co-occurred with a reciprocal subcortical increase (+5.10 broadcasters).
- **Discussion:** Add a dedicated paragraph explaining the **compositional rank coupling** between the 52 subcortical workspace regions and the 117 cortical workspace regions, interpreting the pattern through **fronto-striato-thalamic circuitry** and the **contrast with psychedelic-induced participation increases**, and noting **subcortical SNR / single-module parcellation** as a specific limitation.

---

## 5. Four quick follow-up checks to run on the data machine

Before finalizing any manuscript revision, run these four targeted checks on the `primary50_lag1` participant contrasts (all straightforward additions in R once the notebook executes):

1. **Age/sex sensitivity for `SUB`**: Does `broadcasters_SUB` / `gateways_SUB` retain `p_fwer < .05` in the 16-test family under Freedman–Lane age/sex adjustment?
2. **Coverage (≥80%) and lag-2 sensitivity for `SUB`**: How many subcortical workspace regions survive ≥80% coverage (`primary80`), and does the `SUB` shift persist or vanish like `FPN`?
3. **Continuous `SUB` participation components**: Within the 52 `SUB` workspace regions, did `redundancy_pc` increase, `synergy_pc` decrease, or both?
4. **Motion diagnostic for `SUB`**: What is the Spearman correlation ($\rho$) between within-frontal `mean_fd_mm` change and `broadcasters_SUB` change (analogous to Table S3's $\rho = .36$ for `FPN`)?
