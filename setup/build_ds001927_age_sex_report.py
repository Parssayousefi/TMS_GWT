"""Build the age/sex comparison note from verified saved analyses."""
import analyse_ds001927_age_sex as analysis
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


def main():
    out = analysis.OUT
    frame = pd.read_csv(out/'age_sex_results.csv', float_precision='round_trip')
    values = pd.read_csv(out/'participant_contrasts.csv', index_col='subject', float_precision='round_trip')
    demo = pd.read_csv(out/'analysis_demographics.csv', index_col='subject', float_precision='round_trip')
    if not values.index.equals(demo.index):
        raise ValueError('Participant order mismatch')
    basic = analysis.fit_changes(values.to_numpy(), np.empty((len(values),0)))
    comparison = frame[['source','variant','contrast','family','site','metric','family_index','y_index',
                        'p_holm_parametric','p_holm_hc3']].copy()
    for _, block in comparison.groupby('family_index', sort=False):
        cols = block.y_index.to_numpy()
        comparison.loc[block.index,'p_holm_parametric_unadjusted'] = multipletests(
            basic['p_parametric'][cols],method='holm')[1]
        comparison.loc[block.index,'p_holm_hc3_unadjusted'] = multipletests(
            basic['p_hc3'][cols],method='holm')[1]
    comparison.to_csv(out/'alternative_inference_comparison.csv',index=False)

    def get(source,variant,contrast,family,site,metric):
        selected=frame[(frame.source==source)&(frame.variant==variant)&(frame.contrast==contrast)
                       &(frame.family==family)&(frame.site==site)&(frame.metric==metric)]
        if len(selected)!=1: raise ValueError('Ambiguous report row')
        return selected.iloc[0]
    selected=[
        ('Frontal post-pre: FPN broadcasters',get('focused_roles','primary50_lag1','fro_post_minus_pre','roles_four','fro','broadcasters_FPN')),
        ('Frontal post-pre: FPN gateways (two gateways)',get('focused_roles','primary50_lag1','fro_post_minus_pre','gateways_two','fro','gateways_FPN')),
        ('Frontal post-pre: FPN gateways (four roles)',get('focused_roles','primary50_lag1','fro_post_minus_pre','roles_four','fro','gateways_FPN')),
        ('Frontal-control: FPN broadcasters',get('focused_roles','primary50_lag1','fro_minus_ctr','roles_four','fro','broadcasters_FPN')),
        ('Frontal-control: FPN gateways',get('focused_roles','primary50_lag1','fro_minus_ctr','roles_four','fro','gateways_FPN')),
        ('Frontal-control: DAN gateways',get('focused_roles','primary50_lag1','fro_minus_ctr','roles_four','fro','gateways_DAN')),
        ('Frontal-control: DAN broadcasters',get('focused_roles','primary50_lag1','fro_minus_ctr','roles_four','fro','broadcasters_DAN')),
        ('Occipital-control: DAN gateways (joint gateway family)',get('focused_roles','secondary50_lag1','joint_active_site_minus_ctr','gateways_two','occ','gateways_DAN')),
        ('Occipital-control: DAN gateways (joint role family)',get('focused_roles','secondary50_lag1','joint_active_site_minus_ctr','roles_four','occ','gateways_DAN')),
        ('Frontal-control: primary PhiR, nats',get('original_pid','lag1','site_minus_ctr','primary','fro','primary50__phi_r')),
        ('Frontal-control: primary storage, nats',get('original_pid','lag1','site_minus_ctr','primary','fro','primary50__storage')),
        ('Frontal-control: outside source synergy, nats',get('outside_information','primary50_lag1','fro_minus_ctr','outside_three','fro','outside_synergy_total')),
        ('Frontal post-pre: outside source synergy, nats',get('outside_information','primary50_lag1','fro_post_minus_pre','outside_three','fro','outside_synergy_total')),
        ('Frontal-control: outside Phi, nats',get('outside_information','primary50_lag1','fro_minus_ctr','outside_three','fro','outside_phi')),
    ]
    rows=['| Comparison | Estimate | Original FWER p | Age/sex-adjusted FWER p | Tests in family |',
          '| --- | ---: | ---: | ---: | ---: |']
    for label,r in selected:
        rows.append(f'| {label} | {r.estimate:+.6f} | {r.original_p_fwer:.4f} | {r.p_fwer_adjusted:.4f} | {r.n_tests} |')
    fpn=selected[0][1];occ=selected[7][1]
    robust=[]
    for label,r in [('Frontal FPN broadcaster change',fpn),('Occipital-control DAN gateway change',occ)]:
        s=comparison.loc[r.name]
        robust.append(f'| {label} | {s.p_holm_hc3_unadjusted:.4f} | {s.p_holm_hc3:.4f} |')
    sensitivity=frame[(frame.source=='focused_roles') & (
        ((frame.contrast=='fro_post_minus_pre')&(frame.family=='roles_four')&(frame.metric=='broadcasters_FPN')) |
        ((frame.contrast=='joint_active_site_minus_ctr')&(frame.family=='gateways_two')&(frame.site=='occ')&(frame.metric=='gateways_DAN')))]
    sensrows=['| Candidate | Variant | Estimate | Original FWER p | Adjusted FWER p |',
              '| --- | --- | ---: | ---: | ---: |']
    for r in sensitivity.itertuples():
        sensrows.append(f'| {r.site}: {r.metric} | {r.variant} | {r.estimate:+.4f} | {r.original_p_fwer:.4f} | {r.p_fwer_adjusted:.4f} |')
    complete=analysis.role.queue.read(out/'completion.json')
    new=int((~frame.original_supported & frame.age_sex_supported).sum())
    lost=int((frame.original_supported & ~frame.age_sex_supported).sum())
    body=f'''# ds001927: age and sex adjustment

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

{chr(10).join(rows)}

All {len(frame)} result rows from {frame.family_index.nunique()} previously
defined families were rerun ({values.shape[1]} distinct participant-contrast
vectors; several appear in more than one family). There are **{new} newly
supported rows and {lost} lost supported rows** using the original versus
adjusted maximum-t procedures. These counts are not independent discoveries.
Family-wise correction remains within each named family, not across all
analysis choices combined.

The main frontal broadcaster candidate retains the same estimate of -1.619
regions. Its adjusted marginal 95% OLS interval is
[{fpn.ci_low:.3f}, {fpn.ci_high:.3f}]. Age and sex jointly account for
{100*fpn.r_squared:.1f}% of its observed between-participant change variance.
The occipital-control DAN candidate remains +0.714 regions, adjusted interval
[{occ.ci_low:.3f}, {occ.ci_high:.3f}], with {100*occ.r_squared:.1f}% of variance
accounted for. These are descriptive in-sample R-squared values, not validated
predictions or significant demographic associations.

## Coverage and lag checks remain unfavorable

{chr(10).join(sensrows)}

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
{chr(10).join(robust)}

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
All {complete['validation']['statsmodels_checked_columns']} distinct models
match independent statsmodels OLS and HC3 fits. Thirty-two actual-data sign
patterns were checked by explicit full refits, maximum absolute t discrepancy
{complete['validation']['maximum_signed_t_error']:.2g}. Input hashes remained
unchanged, and all participant contrast means reproduce their original values.

Full tables: [adjusted and original results](../output/ds001927_age_sex_20261130/age_sex_results.csv),
[alternative inference comparison](../output/ds001927_age_sex_20261130/alternative_inference_comparison.csv),
[demographic design](../output/ds001927_age_sex_20261130/analysis_demographics.csv),
[participant contrasts](../output/ds001927_age_sex_20261130/participant_contrasts.csv),
and [completion receipt](../output/ds001927_age_sex_20261130/completion.json).

The earlier [focused report](DS001927_FOCUSED_FOLLOWUP_20261130.md) retains the
unadjusted analyses, spatial Dice and s011 diagnostic figures.
'''
    report=analysis.role.r.ROOT/'docs/DS001927_AGE_SEX_RESULTS_20261130.md'
    report.write_text(body,encoding='utf-8')
    analysis.role.r.save(out/'report_receipt.json',dict(completed_utc=analysis.role.r.now(),
        report_sha256=analysis.role.r.sha(report), script_sha256=analysis.role.r.sha(__file__),
        alternative_comparison_sha256=analysis.role.r.sha(out/'alternative_inference_comparison.csv')))
    print(chr(10).join(rows[:5]))
    print(chr(10).join(robust))
    print('Wrote',report)


if __name__=='__main__': main()
