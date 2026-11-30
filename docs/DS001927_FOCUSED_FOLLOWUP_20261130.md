# ds001927: focused roles, workspace overlap and participant audit

Verified 30 November 2026. This follows the user's questions about the FPN/DAN
family, frontal-only changes, workspace composition, s011, Aachen replication,
rank ties and questionnaires. All results use the same 21 complete participants.
No exclusion or continuous-motion adjustment was introduced. These are raw PID
results; conditional-null normalization for this cohort remains pending.

**Additional age/sex check:** the [demographic sensitivity report](DS001927_AGE_SEX_RESULTS_20261130.md)
reruns the inferential families with centered age and sex. The two focused
maximum-t candidates remain, with p=.0243 and .0456, but direct frontal-control
results and the outside-workspace comparison remain unsupported. The original
unadjusted results below are preserved.

## What the follow-up establishes

The data contain two exploratory candidates: fewer FPN broadcasters after the
frontal session, and more DAN gateways after occipital stimulation relative to
control. Both depend on analysis choices. The frontal-versus-control FPN result
remains unsupported. The Aachen outside-workspace total-synergy decrease is not
reproduced. Spatial overlap with the frozen reference is descriptive and does
not establish either a treatment effect or stability.

The newly derived pretreatment workspace has Dice **0.738** against the frozen
Yousefi/HCP workspace on identical covered parcels. The Dice is **0.727** between
frontal pre/post maps and **0.612** between control pre/post maps.

## Literature-focused families and frontal-only analysis

The Yousefi findings motivate a focused FPN/DAN comparison. Its original primary
network family was **FPN and DMN**; DAN was in the exploratory family, although
FPN and DAN gateway increases occurred across all four classic-psychedelic
conditions. The paper tested gateways once per network rather than treating the
nearly reciprocal broadcaster counts as independent replication. This is clear
in its [methods and supplementary figure description](https://www.biorxiv.org/content/10.64898/2026.09.28.755172v1.full).

Here, the focused gateway family contains two outcomes, FPN and DAN. If either
role can support a claim, the family contains four outcomes, the two roles in
each network. For secondary site comparisons we jointly cover frontal-control
and occipital-control, producing four gateway tests or eight role tests.
Two-sided exact maximum-|t| correction uses all 2,097,152 participant-level sign
patterns and preserves outcome dependence. The original 16/32-network-role
results remain in the [29 November report](DS001927_PID_WORKSPACE_RESULTS_20261129.md).
These narrower analyses were requested after those results and are exploratory.

| Comparison | Outcome | Mean change, regions | Exact unadjusted p | Focused gateway FWER p | Focused role FWER p |
| --- | --- | ---: | ---: | ---: | ---: |
| Frontal change minus control change | FPN gateways | +1.476 | .3808 | .5547 | .5920 |
| Frontal change minus control change | FPN broadcasters | -1.857 | .2427 | — | .4294 |
| Frontal change minus control change | DAN gateways | +0.333 | .5568 | .7720 | .7840 |
| Frontal change minus control change | DAN broadcasters | -0.429 | .4550 | — | .6818 |
| Frontal post minus pre | FPN gateways | +1.286 | .0459 | .0897 | .0996 |
| Frontal post minus pre | FPN broadcasters | -1.619 | .0116 | — | .0211 |
| Frontal post minus pre | DAN gateways | +0.048 | 1.0000 | 1.0000 | 1.0000 |
| Frontal post minus pre | DAN broadcasters | -0.095 | .8716 | — | .9781 |

The frontal broadcaster marginal 95% interval is [-2.766, -0.472] regions.
Frontal-only tests answer whether measurements changed over that session.
They cannot isolate an effect specific to frontal stimulation from time,
repeated scanning, or nonspecific stimulation effects. Both analyses are paired
within participant; subtracting control does not discard pairing. A significant
within-session test and an unsupported site contrast are compatible, as the
null hypotheses and uncertainties differ. See the general inference issue in
[Bland and Altman](https://pmc.ncbi.nlm.nih.gov/articles/PMC3286439/).

The frontal-only broadcaster decrease is not retained at >=80% common coverage
(-0.095 regions; four-role FWER p=.9887) or lag 2 (-1.381; p=.2235). Stricter
coverage changes the graph and eligible regions, so this checks dependence on
the analyzed graph, rather than simply repeating the same estimand at higher
quality. The result is not yet a robust frontal-specific reorganization.

![Frontal-only and direct site comparisons](../output/ds001927_focused_followup_20261130/focused_role_comparisons.png)

## Why gateways and broadcasters need not have identical p-values

For each of the 35 fixed FPN workspace regions, the difference between its
synergy-participation rank and redundancy-participation rank is positive
(gateway), negative (broadcaster), or exactly zero (neither). A region can have
the same rank in two different lists even when neither list contains duplicate
participation values. This treatment of zero rank differences also appears
explicitly in the Yousefi methods.

The identity `gateways + broadcasters + ties = 35` holds for every scan, and
`change in gateways + change in broadcasters + change in ties = 0` holds for
every participant. Across frontal sessions the mean changes are **+1.2857,
-1.6190 and +0.3333**, respectively. Summed over participants these are +27,
-34 and +7 region counts. Thus the counts reconcile exactly. Their differences
vary across participants (gateway-change SD 2.630; broadcaster-change SD 2.519),
producing different test statistics and p-values. If tie counts never changed,
the two changes would be exact negatives with identical two-sided p-values.
They should not be interpreted as independent evidence.

## The secondary occipital DAN candidate

In the six-run graph, OCC-control DAN gateways increase by **0.714** regions
(95% interval [0.173, 1.256]; exact p=.02097). This passes the joint four-test
FPN/DAN gateway family, **p=.04796**, but not the joint eight-test family
including broadcasters, **p=.05518**. The original 32-test family gives p=.1721.
Literature motivation supports specifying a smaller question; it does not
make several hypotheses a single uncorrected test.

The candidate is fragile. At >=80% coverage its estimate is **0.000**, p=1.
At lag 2 it reverses to **-0.810**, joint gateway FWER p=.3173. Across all 21
single-participant omissions, the lag-1 estimate remains positive (+0.60 to
+0.80), but corrected p-values range .0220–.1016; only 9/21 are below .05.
These omissions are diagnostics, not independent tests or exclusion decisions.
The result therefore does not establish a reproducible DAN gateway increase.

## Workspace composition and Dice

The 169/235 numbers refer to the **fixed external workspace after coverage
restriction**, not an independently recovered TMS workspace. For this analysis
we derived a new workspace using the unchanged synergy/redundancy node-strength
rank definition. Frontal and control pretreatment strengths were averaged within
each participant, then across the 21 participants. No HCP or psychedelic
interaction matrices were recalculated.

The baseline TMS workspace contains **178 of 347** eligible regions. It shares
128 regions with the covered HCP mask (169 regions):

`Dice = 2 × 128 / (178 + 169) = 0.737752`.

| Network | TMS baseline: workspace / eligible | TMS percent | Yousefi/HCP, same coverage | Yousefi/HCP, full atlas | Luppi published cortical role map* |
| --- | ---: | ---: | ---: | ---: | ---: |
| VIS | 16/54 | 29.6% | 35.2% | 41.0% | 36.1% |
| SMN | 5/58 | 8.6% | 5.2% | 3.9% | 1.3% |
| DAN | 18/36 | 50.0% | 30.6% | 32.6% | 43.5% |
| VAN | 11/46 | 23.9% | 19.6% | 21.3% | 21.3% |
| LIM | 0/1 | 0.0% | 100.0% | 69.2% | 76.9% |
| FPN | 27/39 | 69.2% | 89.7% | 90.4% | 92.3% |
| DMN | 53/60 | 88.3% | 65.0% | 70.3% | 82.4% |
| SUB | 48/53 | 90.6% | 98.1% | 98.1% | Not supplied |

Percentages describe the fraction of each network in the workspace; these are
not the fraction of the workspace contributed by each network. The near-absence
of eligible limbic cortex makes its comparison uninformative. In 2,000
participant bootstraps, TMS fractions have 95% percentile intervals of
41.0–84.6% for FPN, 27.8–58.3% for DAN and 70.0–88.3% for DMN.

*The [published Luppi source workbook](https://cdn.elifesciences.org/articles/88173/elife-88173-fig2-data1-v1.xlsx)
contains 400 signed cortical map values, with 196 nonzero entries. The last
column counts nonzero mapped roles, assuming standard Schaefer-400 seven-network
row order. It is not an unambiguous binary workspace mask: zero-valued rank ties
cannot be distinguished from excluded regions, and subcortex is absent. Treat
these numbers as provisional map summaries. The broad transmodal emphasis is
consistent with [Luppi's report](https://doi.org/10.7554/eLife.88173).

| Comparison, identical eligible parcels | Dice |
| --- | ---: |
| TMS baseline versus covered Yousefi/HCP, 347 parcels | .738 |
| Same comparison, >=80% coverage, 239 parcels | .728 |
| Frontal pre versus post, 347 parcels | .727 |
| Control pre versus post, 347 parcels | .612 |
| Frontal pre versus control pre, 347 parcels | .661 |
| TMS baseline versus Yousefi/HCP, covered cortex only | .656 |
| TMS baseline versus Luppi nonzero role map, covered cortex only* | .715 |
| Yousefi/HCP versus Luppi nonzero role map, full cortex only* | .815 |

Within-network TMS-versus-HCP Dice is .806 for FPN, .414 for DAN, .783 for
DMN and .940 for subcortex. The subcortical overlap raises the overall Dice;
the cortical-only value is reported separately for fair comparison. These
are group-map overlap summaries, with no spatial-null significance test or
test of a difference between session Dice values. They do not establish that
the same exact workspace was recovered or that stimulation preserved it.

![Workspace composition with distinct denominators](../output/ds001927_focused_followup_20261130/workspace_network_composition.png)

## s011: unusual outcomes, no established processing failure

s011 has FPN gateways **15 -> 13** after frontal stimulation and **7 -> 27**
after control stimulation. The site contrast is -22 gateways and +21
broadcasters. The modified robust z-scores are -5.40 and +5.17, respectively;
both fall outside the corresponding 1.5-IQR fences. The conspicuous change
arises in the control session and affects many regional rank scores.

All four scans pass the existing motion criteria (mean FD .083–.110 mm;
no FD >.5 mm frames). All 35 included FPN parcels meet >=50% coverage in
every run. There are nonetheless diagnostic concerns: FRO-pre mean FPN
coverage is 90.0%, second-lowest in the cohort, and CTR-pre has standardized
DVARS >1.5 in 19.4% of retained frames, fourth-highest, versus 2.2% in CTR-post.
The DVARS trace has bursts despite low displacement. This is a signal-quality
flag, not an existing exclusion criterion or proof of corrupted data.

Four retained 592-by-454 signal files have distinct hashes and expected scan
identities. Recomputing every PID atom and composite for all 60,031 pairs in
each s011 scan reproduces the cache exactly (maximum discrepancy 0). Signal
amplitude ratios and deconvolved autocorrelation are within cohort ranges.
BOLD-reference overlays show inferior signal loss, without an obvious gross
whole-brain/atlas displacement in the inspected slices. These checks identify
no fundamental calculation or identity error. They do not establish perfect
signal quality. s011 remains included; deleting it because a p-value improves
would not be a defensible QC rule.

![s011 paired outcomes and influence](../output/ds001927_focused_followup_20261130/s011_diagnostics/participant_outcome_plots.png)

![s011 relative to matched-condition QC](../output/ds001927_focused_followup_20261130/s011_diagnostics/participant_quality_comparison.png)

Additional plots: [motion/DVARS](../output/ds001927_focused_followup_20261130/s011_diagnostics/subject_motion_dvars.png),
[signal carpets](../output/ds001927_focused_followup_20261130/s011_diagnostics/subject_signal_carpets.png),
[regional rank shifts](../output/ds001927_focused_followup_20261130/s011_diagnostics/subject_fpn_rank_shift.png),
and [spatial coverage](../output/ds001927_focused_followup_20261130/s011_diagnostics/subject_spatial_coverage.png).

## Aachen outside-workspace comparison

The QC-enforced Aachen candidate was **total source synergy**
(`str + stx + sty + sts`) averaged over outside-outside pairs, not Phi.
Its raw change was -0.008544 nats in 13 participants. Using the same measure
and external-workspace definition in ds001927 gives:

| ds001927 comparison | Measure | Change, nats | Marginal 95% CI | Exact p | FWER3 p |
| --- | --- | ---: | --- | ---: | ---: |
| Frontal post minus pre | Outside total source synergy | +.000766 | [-.031815, .033347] | .9613 | 1.0000 |
| Frontal change minus control change | Outside total source synergy | -.003635 | [-.048016, .040747] | .8648 | .9966 |
| Frontal post minus pre | Outside Phi | -.001061 | [-.006145, .004024] | .7181 | .9660 |
| Frontal change minus control change | Outside Phi | +.002555 | [-.006324, .011434] | .5661 | .8859 |

The three-outcome family includes total source synergy, Phi and PhiR.
The original two-test Aachen-motivated family's conclusion is unchanged.
Neither stricter coverage nor lag 2 supplies a supported decrease. There is
no evidence here for the Aachen-like outside-workspace effect; the estimates
and broad intervals do not show that such an effect is impossible.

## Questionnaire availability

The downloaded ds001927 v2.1.0 public release supplies participant ID, sex and
age in [participants.tsv](https://raw.githubusercontent.com/OpenNeuroDatasets/ds001927/master/participants.tsv),
with [matching metadata](https://raw.githubusercontent.com/OpenNeuroDatasets/ds001927/master/participants.json).
No phenotype, subjective-rating or behavioral-outcome files were found in the
raw release. The [original paper](https://doi.org/10.1126/sciadv.aay2739) reports
imaging effects; its listed supplements cover demographics/targets, connectivity
and imaging analyses. It does not report a phenomenology questionnaire.

Thus a Yousefi-style correlation of FPN change with subjective change cannot
currently be performed for these participants. Unreleased pre/post ratings
would have to be obtained from the original authors if they exist. This is an
availability conclusion, not proof that no informal assessments were ever
collected. SUDMEX craving/impulsivity scores cannot be linked to these different
participants. No questionnaire association has been run or inferred.

## Reproducibility

The [follow-up specification](../PROVENANCE/ds001927_preprocessing_20261126/focused_followup_20261130.json)
and generated manifests preserve the chosen measures and source hashes.
The focused primary direct, frontal-only, secondary gateway and secondary role
p-values were reproduced exactly by a separate implementation that explicitly
signs observations and recalculates sample standard deviations. Independent
participation/rank calculations verify every sensitivity scan. Three focused
tests cover pairing with large participant offsets, denominator distinctions,
and diagnostic calculations. Role-count conservation and Dice arithmetic pass.

Key output tables are [focused roles](../output/ds001927_focused_followup_20261130/focused_role_tests.csv),
[secondary sensitivities](../output/ds001927_focused_followup_20261130/verification/secondary_sensitivity_tests.csv),
[all secondary gateway omissions](../output/ds001927_focused_followup_20261130/verification/secondary_gateway_all_omissions.csv),
[composition](../output/ds001927_focused_followup_20261130/workspace_network_composition.csv),
[Dice](../output/ds001927_focused_followup_20261130/ties_and_dice/workspace_dice_comparisons.csv),
[participant tie accounting](../output/ds001927_focused_followup_20261130/ties_and_dice/participant_role_tie_identity.csv),
and [outside-workspace tests](../output/ds001927_focused_followup_20261130/outside_information_tests.csv).
