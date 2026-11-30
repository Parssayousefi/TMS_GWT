# ds001927: paired PID and workspace-role results

Verified 29 November 2026. This note reports the completed raw analysis and
the requested broadcaster/gateway follow-up. Conditional-null normalization
has not yet been completed for this cohort.

**30 November update:** the [focused follow-up](DS001927_FOCUSED_FOLLOWUP_20261130.md)
adds FPN/DAN correction families, frontal-only changes, secondary robustness,
workspace composition/Dice, exact tie accounting and a deeper s011 audit.
The dated families and results below are preserved. The narrower analyses
identify two fragile candidates without establishing a frontal-specific effect.

## Finding

Frontal stimulation did not produce a supported change in integration,
storage, or workspace-role counts relative to the active control site.
FPN estimates point toward more gateways and fewer broadcasters, resembling
the direction in the Yousefi preprint, but their uncertainty is large and
the gateway estimate approaches zero with stricter coverage. These data do
not establish either a psychedelic-like reorganization or workspace stability.

All 23 participants completed downstream processing; 136 of 138 scans passed
motion QC. The main comparison includes 21 participants with all four required
scans. For each participant and each outcome we calculate:

`(frontal post - frontal pre) - (control post - control pre)`.

The same participant contributes both site changes. Scans, edges and regions
are never counted as independent participants. Control is active
temporoparietal stimulation, not sham; the frontal target is dorsoanterior
prefrontal cortex and should not automatically be equated with the earlier
DLPFC cohorts. The occipital session is a secondary active-site comparison.
See the [dated analysis plan](DS001927_SITE_COMPARISON_PLAN_20261126.md) and
[Castrillon et al.](https://doi.org/10.1126/sciadv.aay2739).

## Primary information measures

Values are mean within-person site contrasts in nats. Intervals are marginal
95% t intervals; corrected p-values use all 2,097,152 joint participant sign
patterns and the maximum absolute t statistic across the two endpoints.

| Measure | Frontal change | Control change | Site contrast | 95% interval | Raw p | FWER p |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| Redundancy-corrected integration, PhiR | -0.001742 | -0.003624 | +0.001881 | -0.006370 to +0.010133 | .6538 | .8642 |
| Information storage | +0.012764 | +0.027788 | -0.015023 | -0.127744 to +0.097697 | .7826 | .9509 |

Neither the 12 secondary processing-mode comparisons nor the two
Aachen-motivated synergy contrasts survived their stated family-wise
corrections. Outside-workspace total source synergy had a frontal-versus-
control estimate of -0.003635 nats (FWER p=.9690). The direct outside-minus-
inside contrast was -0.009167 nats (p=.7776). Thus ds001927 does not supply
supporting evidence for the exploratory raw Aachen decrease. These protocols
and populations also differ, so this is not a claim of identical interventions.

The stricter mean-FD gate retains the same 21 people and gives identical
primary results. Coverage >=80%, lag 2 and leave-one-participant-out analyses
do not support either primary effect. No continuous FD predictor was added.

## Broadcasters and gateways: comparison with Yousefi

We used the publication's definitions: participation coefficients for
persistent synergy (`sts`) and redundancy (`rtr`) across the eight atlas
modules, followed by average-tie ranks within the fixed HCP workspace.
Higher synergy-PC rank than redundancy-PC rank defines a gateway; the reverse
defines a broadcaster. Equal ranks are retained as ties. Participation is
calculated using all coverage-eligible parcels, not only workspace parcels.
The source is the [Yousefi preprint](https://www.biorxiv.org/content/10.64898/2026.09.28.755172v1.full),
sections 2a and 5d–f, checked against its
[local XML](../manuscript/aachen_brief_report/sources/yousefi2026.xml) and the
frozen publication notebook. No HCP or psychedelic analyses were rerun.

The main graph has 347 parcels, including **169 of the original 235 workspace
regions**. It contains 35 FPN and 11 DAN workspace regions. The same parcels
and denominators are used in every participant and condition. Reduced
coverage changes both participation and ranks; identical definitions do not
make absolute counts directly equivalent to the full-coverage preprint.

| Role | Frontal pre -> post | Frontal change | Control pre -> post | Control change | Site contrast | 95% interval | Raw p | FWER16 p |
| --- | --- | ---: | --- | ---: | ---: | --- | ---: | ---: |
| FPN gateways | 5.62 -> 6.90 | +1.29 | 5.71 -> 5.52 | -0.19 | +1.48 | -1.71 to +4.66 | .3808 | .9790 |
| FPN broadcasters | 29.29 -> 27.67 | -1.62 | 29.05 -> 29.29 | +0.24 | -1.86 | -4.92 to +1.20 | .2427 | .9194 |
| DAN gateways | 0.57 -> 0.62 | +0.05 | 0.90 -> 0.62 | -0.29 | +0.33 | -0.66 to +1.32 | .5568 | .9969 |
| DAN broadcasters | 10.43 -> 10.33 | -0.10 | 10.05 -> 10.38 | +0.33 | -0.43 | -1.45 to +0.60 | .4550 | .9896 |

Counts are participant means. Fourteen of 21 participants have a positive
FPN gateway site contrast, but the group estimate remains uncertain.
Gateway and broadcaster changes are related because they partition a fixed
set of regions together with ties; they are not independent confirmations.
The FPN gateway contrast is +4.22 percentage points of its 35 eligible
workspace regions, and the DAN gateway contrast is +3.03 percentage points
of its 11 eligible regions. Proportions do not remove the effect of missing
regions on the underlying graph.

Yousefi reported increased FPN and DAN gateway counts under classic
psychedelics, alongside increased mean redundancy participation. Here the
FPN/DAN count estimates share that direction, but mean redundancy participation
decreases by 0.005867 (raw p=.2151), and mean synergy participation decreases
by 0.000162 (raw p=.7346). The four-outcome literature family gives corrected
p=.8092, .9434, .6156 and .9941 for FPN gateways, DAN gateways, redundancy PC
and synergy PC, respectively. This is an inconclusive directional resemblance,
not evidence of the same multivariate pattern.

![Workspace role site contrasts](../output/ds001927_workspace_roles_20261129/workspace_role_changes.png)

![Paired gateway changes](../output/ds001927_workspace_roles_20261129/paired_gateway_changes.png)

## Full role inventory and sensitivities

This is a user-requested exploratory follow-up after the initial PID results.
The [role analysis specification](../PROVENANCE/ds001927_preprocessing_20261126/workspace_role_followup_plan_20261129.json)
was saved before role extraction. Its families are total gateways/broadcasters
(2), all eight networks by two roles (16), and the four literature outcomes
above (4). The last two families overlap and do not provide independent
corroboration. We report both; the network family covers all broadcaster/
gateway claims. No single correction across every analysis in the project is
claimed. Exact sign flips require symmetric participant contrasts under the
null, as specified in the original plan.

| Network | Eligible workspace regions | Gateway site contrast | FWER16 p | Broadcaster site contrast | FWER16 p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Visual | 19 | +0.48 | 1.0000 | -0.52 | .9999 |
| Somatomotor | 3 | -0.24 | .9773 | +0.24 | .9773 |
| Dorsal attention | 11 | +0.33 | .9969 | -0.43 | .9896 |
| Salience/ventral attention | 9 | +0.38 | .9971 | -0.29 | .9996 |
| Limbic | 1 | +0.10 | .8478 | -0.10 | .8478 |
| Frontoparietal | 35 | +1.48 | .9790 | -1.86 | .9194 |
| Default mode | 39 | +0.86 | .9960 | -0.86 | .9949 |
| Subcortical | 52 | -3.52 | .8990 | +3.76 | .8816 |

Total gateway and broadcaster site contrasts are -0.14 and -0.05 regions
(FWER2 p=.9912 and 1.0000). Their sum need not be zero because ties can change.
Under stricter coverage, total gateways increase by 3.00 and broadcasters
decrease by 3.48 (FWER2 p=.1256 and .0753); neither is supported.

With >=80% coverage, 239 parcels and 115 workspace regions remain, including
16 FPN and 6 DAN regions. FPN gateway/broadcaster contrasts become -0.05/+0.10,
and DAN +0.05/0.00; all four network-family p-values are 1. At lag 2, FPN
contrasts are +1.48/-1.33, whereas DAN reverses to -0.62/+0.71; none survives
correction. Stricter coverage changes the analyzed graph and its estimand,
rather than simply increasing measurement quality for the original graph.

The six-run secondary graph has 343 parcels and 168 workspace regions.
Testing both FRO-control and OCC-control doubles each family (4, 32, 8).
The most notable secondary role contrast is **OCC-control DAN gateways
+0.71 regions** (raw p=.0210; network FWER32 p=.1721; literature FWER8 p=.0807).
DAN broadcasters decrease by 0.62 (raw p=.0383; network FWER32 p=.2754).
Mean synergy participation decreases by 0.000609 (raw p=.0208; literature
FWER8 p=.2379). None survives its declared family. The unadjusted occipital
results cannot establish a frontal-specific or replicated preprint effect.
All 110 main/sensitivity/family rows are retained in the linked results file.

After inspecting the paired plots, we checked every single-participant
omission for the main 16-network-role family. FPN gateway estimates remain
positive (+0.90 to +2.65), but none survives correction (minimum FWER16
p=.1184). FPN broadcaster estimates range from -1.30 to -3.00. Only omitting
s011 gives a corrected broadcaster result (p=.0419); the other omissions
do not. This diagnostic does not establish robustness: the full-sample result
is unsupported, and these p-values do not correct for searching across 21
possible omissions.

For s011, FPN gateways change 15 -> 13 after frontal stimulation and 7 -> 27
after control stimulation, producing a site contrast of -22. The corresponding
broadcaster site contrast is +21. We rechecked its saved QC: all four main
scans pass both motion gates (mean FD .083–.110 mm, no above-threshold FD
frames), and signal/HRF checks pass. Its prior limited anatomical review
records inferior frontal dropout in several control/occipital runs, already
addressed by the common-coverage rule. It supplies no independent basis for
excluding this participant. All 21 remain included; the full omission
inventory and QC receipt are linked below.

## Independent checks and the benefit of pairing

The audit verified all participant/site/pre-post identities, all 126 unique
analyzed signal hashes, the original analysis source hashes, the complete
downstream receipts and the 504-case empirical MATLAB parity check. It
reconstructed primary PhiR and storage from saved pair atoms (maximum
discrepancy 4.44e-16 nats) and reproduced the exact primary p-values using an
independent implementation that explicitly recalculates signed sample SDs.
For every role scan, independent row-wise participation calculations and
average-tie ranks agree with the publication helpers. Five focused tests cover
ROI remapping, missing pairs, role ties, fixed denominators and exact inference.
A further independent reconstruction reproduces all saved regional counts and
all 16 main network-role raw/corrected p-values exactly, using round-trip CSV
parsing. All output and source hashes match the release receipts.

Pairing removes stable between-person offsets, but its precision benefit
depends on the observed correlations. For frontal PhiR pre/post, pairing
reduces the standard error from a hypothetical unpaired 0.002678 to 0.001986
(about 26%). For the final frontal-minus-control change contrast, the two
site changes correlate at -0.450, so the paired standard error is 0.003956
versus a hypothetical unpaired 0.003305 (about 20% larger). Storage's final
paired standard error is 0.054038 versus 0.054877 (about 2% smaller).
These comparisons describe this sample; they do not justify discarding the
within-person design or choosing a test by its standard error.

## Files and next unresolved step

- [All role tests, condition means and intervals](../output/ds001927_workspace_roles_20261129/role_site_contrasts.csv)
- [Participant pre/post counts and changes](../output/ds001927_workspace_roles_20261129/within_participant_role_changes.csv)
- [Participant role transitions by network](../output/ds001927_workspace_roles_20261129/participant_role_transitions.csv)
- [Regional classifications](../output/ds001927_workspace_roles_20261129/regional_roles.csv)
- [Primary audit receipt](../output/ds001927_workspace_roles_20261129/core_audit.json)
- [Independent role validation](../output/ds001927_workspace_roles_20261129/independent_validation.json)
- [All 21 participant-omission diagnostics](../output/ds001927_workspace_roles_20261129/influence_diagnostic/all_network_leave_one_out.csv)
- [Influential participant QC recheck](../output/ds001927_workspace_roles_20261129/influence_diagnostic/influential_subject_qc.json)
- [Pairing precision calculations](../output/ds001927_workspace_roles_20261129/pairing_precision.csv)
- [Original raw PID tests](../output/ds001927_pid_20261128/site_contrast_results.csv)
- [Analysis adapter](../setup/analyse_ds001927_workspace_roles.py)

The unresolved processing step is fresh conditional-null calibration and
normalization using this cohort's passing baselines, actual TR and retained
lengths. Participation coefficients and normalized rank scores are not that
normalization. The completed raw analyses presently do not establish a
site-specific PID or workspace-role effect.
