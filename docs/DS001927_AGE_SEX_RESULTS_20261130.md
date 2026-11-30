# ds001927: age and sex adjustment

Verified 30 November 2026. **Age/sex adjustment does not materially change the
main inferential conclusions.** The frontal-session FPN broadcaster candidate
and the narrowly corrected occipital DAN gateway candidate retain maximum-t
support. Direct frontal-versus-control role effects, the primary PID outcomes,
and the Aachen-motivated outside-workspace effect remain unsupported. Neither
candidate becomes robust across coverage or lag choices.

## Sample and model

All **21** previously analyzed participants remain included: **12 F / 9 M**,
mean age **25.48 years**, range **19–32**. Sex categories are those provided in
the public participant metadata. Demographics were joined by subject ID.
No missing demographic values, new exclusions, or additional FD covariates
were introduced. s011 remains included. No preprocessing, PID, HCP reference
or psychedelic analysis was rerun.

For each existing participant-level contrast we fitted:

`contrast = intercept + age_slope × (age − 25.47619) + sex_slope × (male − 9/21)`.

The outcome is either the existing within-session post-pre change or the
within-participant difference of site changes. This preserves pairing. Age and
sex main effects already cancel between the same person's conditions; the
additional model accounts for age/sex dependence of individual changes.

The intercept estimates average change at the cohort's own demographic
composition. Centering makes its estimate algebraically equal to the original
sample mean; adjustment changes residual variation, degrees of freedom,
uncertainty and inference. Unchanged point estimates are therefore expected,
not evidence that demographic influences are exactly absent. The adjusted
model has **18**, rather than 20, residual degrees of freedom.

## Comparison with the original results

| Comparison | Estimate | Original FWER p | Age/sex-adjusted FWER p | Tests in family |
| --- | ---: | ---: | ---: | ---: |
| Frontal post-pre: FPN broadcasters | -1.619048 | 0.0211 | 0.0243 | 4 |
| Frontal post-pre: FPN gateways (two gateways) | +1.285714 | 0.0897 | 0.0796 | 2 |
| Frontal post-pre: FPN gateways (four roles) | +1.285714 | 0.0996 | 0.0979 | 4 |
| Frontal-control: FPN broadcasters | -1.857143 | 0.4294 | 0.4210 | 4 |
| Frontal-control: FPN gateways | +1.476190 | 0.5920 | 0.5944 | 4 |
| Frontal-control: DAN gateways | +0.333333 | 0.7840 | 0.7728 | 4 |
| Frontal-control: DAN broadcasters | -0.428571 | 0.6818 | 0.6701 | 4 |
| Occipital-control: DAN gateways (joint gateway family) | +0.714286 | 0.0480 | 0.0456 | 4 |
| Occipital-control: DAN gateways (joint role family) | +0.714286 | 0.0552 | 0.0560 | 8 |
| Frontal-control: primary PhiR, nats | +0.001881 | 0.8642 | 0.8663 | 2 |
| Frontal-control: primary storage, nats | -0.015023 | 0.9509 | 0.9552 | 2 |
| Frontal-control: outside source synergy, nats | -0.003635 | 0.9966 | 0.9971 | 3 |
| Frontal post-pre: outside source synergy, nats | +0.000766 | 1.0000 | 1.0000 | 3 |
| Frontal-control: outside Phi, nats | +0.002555 | 0.8859 | 0.8802 | 3 |

All 228 result rows from 43 previously
defined families were rerun (166 distinct participant-contrast
vectors; several appear in more than one family). There are **0 newly
supported rows and 0 lost supported rows** using the original versus
adjusted maximum-t procedures. These counts are not independent discoveries.
Family-wise correction remains within each named family, not across all
analysis choices combined.

The main frontal broadcaster candidate retains the same estimate of -1.619
regions. Its adjusted marginal 95% OLS interval is
[-2.806, -0.432]. Age and sex jointly account for
4.9% of its observed between-participant change variance.
The occipital-control DAN candidate remains +0.714 regions, adjusted interval
[0.165, 1.264], with 8.6% of variance
accounted for. These are descriptive in-sample R-squared values, not validated
predictions or significant demographic associations.

## Coverage and lag checks remain unfavorable

| Candidate | Variant | Estimate | Original FWER p | Adjusted FWER p |
| --- | --- | ---: | ---: | ---: |
| fro: broadcasters_FPN | primary50_lag1 | -1.6190 | 0.0211 | 0.0243 |
| fro: broadcasters_FPN | primary50_lag2 | -1.3810 | 0.2235 | 0.2022 |
| fro: broadcasters_FPN | primary80_lag1 | -0.0952 | 0.9887 | 0.9862 |
| occ: gateways_DAN | secondary50_lag1 | +0.7143 | 0.0480 | 0.0456 |
| occ: gateways_DAN | secondary50_lag2 | -0.8095 | 0.3173 | 0.3722 |
| occ: gateways_DAN | secondary80_lag1 | +0.0000 | 1.0000 | 1.0000 |

The 80% coverage analysis estimates effects in a smaller graph. Its negative
result does not test exactly the same spatial estimand. Nevertheless, neither
candidate can be described as insensitive to graph coverage or time lag.
All original network-wide families and the secondary processing-mode family
also remain unsupported after age/sex adjustment.

## Inference and robust-variance sensitivity

The adjusted maximum-t tests use Freedman-Lane sign flips of residuals from
the nuisance-only model, then refit the full model. Signs are shared across
outcomes within each correction family. We exhaustively enumerate all
2,097,152 sign assignments, evaluating 1,048,576 representatives because a
global sign reversal has the same absolute statistic. There is no Monte Carlo
sampling error. However, estimation of nuisance effects makes the adjusted
procedure **approximate**, not a finite-sample exact randomization test.
It assumes independent symmetric errors and additive linear age/sex response
effects. The method follows [Winkler et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4010955/).

The specification also retained a separate HC3 robust-standard-error check,
with t reference and Holm correction over the same families. It gives:

| Candidate | Unadjusted HC3 + Holm p | Age/sex-adjusted HC3 + Holm p |
| --- | ---: | ---: |
| Frontal FPN broadcaster change | 0.0375 | 0.0647 |
| Occipital-control DAN gateway change | 0.0568 | 0.0788 |

Neither candidate survives this alternative adjusted check. HC3 and Holm
change the variance estimator and correction method as well as accounting for
demographics, so these p-values should not be substituted silently for the
maximum-t comparison. Both versions are retained to show inferential
sensitivity; no method was selected because it gave significance.

The results support the narrow conclusion that age/sex adjustment leaves the
main maximum-t findings essentially unchanged. It does not resolve the lack
of frontal specificity, the coverage/lag sensitivity, or the absence of an
Aachen-like outside-workspace decrease. It does not establish a subjective
experience effect; this public dataset has no corresponding questionnaire data.

## Verification and outputs

The [dated specification](../PROVENANCE/ds001927_preprocessing_20261126/age_sex_followup_20261130.json)
records the model, sample and tests before fitting. Four tests cover explicit
all-sign refits, invariance to nuisance-only signal, recovery of the original
paired test when covariates are absent, and invalid-design rejection.
All 166 distinct models
match independent statsmodels OLS and HC3 fits. Thirty-two actual-data sign
patterns were checked by explicit full refits, maximum absolute t discrepancy
4e-15. Input hashes remained
unchanged, and all participant contrast means reproduce their original values.

Full tables: [adjusted and original results](../output/ds001927_age_sex_20261130/age_sex_results.csv),
[alternative inference comparison](../output/ds001927_age_sex_20261130/alternative_inference_comparison.csv),
[demographic design](../output/ds001927_age_sex_20261130/analysis_demographics.csv),
[participant contrasts](../output/ds001927_age_sex_20261130/participant_contrasts.csv),
and [completion receipt](../output/ds001927_age_sex_20261130/completion.json).

The earlier [focused report](DS001927_FOCUSED_FOLLOWUP_20261130.md) retains the
unadjusted analyses, spatial Dice and s011 diagnostic figures.
