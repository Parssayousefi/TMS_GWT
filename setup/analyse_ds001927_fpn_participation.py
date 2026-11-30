"""FPN participation follow-up on saved TMS regional outputs only.

Participant is the unit of inference. This follow-up examines the two FPN
components discussed descriptively in the conversation; it changes neither
the earlier role-count families nor the frozen preprocessing/PID results.
"""
import os
for name in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

import analyse_ds001927_workspace_roles as role
import analyse_ds001927_age_sex as age_sex

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output/ds001927_fpn_participation_20261130'
SPEC = ROOT / 'PROVENANCE/ds001927_preprocessing_20261126/fpn_participation_20261130.json'
METRICS = ['redundancy_pc', 'synergy_pc']


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    regional_path = role.OUT / 'regional_roles.csv'
    scan_path = role.OUT / 'scan_role_metrics.csv'
    freeze_path = ROOT / 'PROVENANCE/ds001927_preprocessing_20261126/common_coverage_freeze_20261128.json'
    demo_path = ROOT / 'data/ds001927/participants.tsv'
    paths = [regional_path, scan_path, freeze_path, demo_path]
    hashes = {str(p.relative_to(ROOT)): digest(p) for p in paths}
    people = json.loads(freeze_path.read_text())['participants']['primary']
    assert len(people) == 21 and 's011' in people
    OUT.mkdir(parents=True, exist_ok=True)
    spec = dict(
        created_utc=datetime.now(timezone.utc).isoformat(),
        status='user-requested follow-up after descriptive inspection, not preregistered',
        input_sha256=hashes, participants=people, variant='primary50_lag1',
        outcome='mean participation coefficient across the fixed covered FPN workspace parcels',
        family=METRICS, n_tests_per_family=2,
        contrasts=['frontal post-pre', '(frontal post-pre)-(control post-pre)'],
        correction='Two-sided shared-participant-sign maximum-t across the two FPN PCs, separately within each contrast; not across all project analyses.',
        adjustment='Unadjusted paired inference and existing age/sex-centered Freedman-Lane sensitivity; no extra FD covariate.',
        mechanical_decomposition='Two-factor Shapley decomposition of broadcaster-count change after swapping pre/post synergy and redundancy rank vectors. Descriptive classification arithmetic, not causal mediation or independent confirmation.',
        modifications='New summary adapter only; no preprocessing, PID, HCP or psychedelic reruns.'
    )
    SPEC.write_text(json.dumps(spec, indent=2)+'\n', encoding='utf-8')
    regional = pd.read_csv(regional_path, float_precision='round_trip')
    regional = regional.loc[regional.variant.eq('primary50_lag1')].copy()
    keys = ['subject', 'site', 'task']
    assert set(regional.subject) == set(people)
    assert not regional.duplicated(keys+['roi']).any()
    assert regional.groupby(keys).size().eq(169).all()
    assert len(regional.groupby(keys)) == 4*len(people)
    assert regional.groupby(keys).apply(lambda b: tuple(sorted(b.roi)), include_groups=False).nunique() == 1
    for component in ['synergy', 'redundancy']:
        regional[component+'_rank'] = regional.groupby(keys)[component+'_pc'].rank(method='average')
    np.testing.assert_array_equal(regional.synergy_rank-regional.redundancy_rank, regional.rank_score)
    saved = pd.read_csv(scan_path, float_precision='round_trip').query("variant == 'primary50_lag1'").set_index(keys).sort_index()
    ws = regional.groupby(keys)[METRICS].mean().sort_index()
    for metric in METRICS:
        np.testing.assert_allclose(ws[metric], saved['mean_'+metric], rtol=0, atol=2e-15)
    fpn = regional.loc[regional.network.eq('FPN')].copy()
    assert fpn.groupby(keys).size().eq(35).all()
    assert fpn.groupby(keys).apply(lambda b: tuple(sorted(b.roi)), include_groups=False).nunique() == 1
    scans = fpn.groupby(keys)[METRICS].mean().sort_index()
    counts = fpn.assign(broadcaster=fpn.role.eq('broadcaster')).groupby(keys).broadcaster.sum().sort_index()
    np.testing.assert_array_equal(counts, saved.broadcasters_FPN)
    scans.to_csv(OUT/'scan_fpn_participation.csv')
    changes = scans.xs('restpost', level='task')-scans.xs('restpre', level='task')
    direct = changes.xs('fro', level='site').loc[people]-changes.xs('ctr', level='site').loc[people]
    contrasts = {'fro_post_minus_pre': changes.xs('fro', level='site').loc[people], 'fro_minus_ctr': direct}
    demographics = pd.read_csv(demo_path, sep='\t')
    demographics['subject'] = demographics.participant_id.str.replace('sub-', '', regex=False)
    demographics = demographics.set_index('subject').loc[people]
    assert set(demographics.sex) == {'F', 'M'}
    z = np.column_stack([demographics.age.to_numpy(float), demographics.sex.eq('M').to_numpy(float)])
    z -= z.mean(0)
    rows, person_rows = [], []
    validation = {'rank_and_role_reconstruction': True, 'workspace_mean_crosscheck': True}
    for contrast, values in contrasts.items():
        x = values[METRICS].to_numpy()
        # Independent explicit per-person subtraction verifies the groupby route.
        alternative = []
        for person in people:
            per_site = {}
            for site in ['fro', 'ctr']:
                block = fpn.loc[fpn.subject.eq(person) & fpn.site.eq(site)]
                before = block.loc[block.task.eq('restpre')].set_index('roi')[METRICS]
                after = block.loc[block.task.eq('restpost')].set_index('roi')[METRICS]
                per_site[site] = (after-before).mean().to_numpy()
            alternative.append(per_site['fro'] if contrast == 'fro_post_minus_pre' else per_site['fro']-per_site['ctr'])
        np.testing.assert_allclose(x, alternative, rtol=0, atol=2e-15)
        p, corrected = role.pid.exact_max_t(x)
        # Recompute all signs using explicit signed observations and sample SD.
        independent_p, independent_corrected = role.independent_max_t(x)
        np.testing.assert_array_equal(p, independent_p)
        np.testing.assert_array_equal(corrected, independent_corrected)
        fit, adjusted_p, adjusted_corrected = age_sex.max_t_adjusted(x, z, [np.arange(2)])
        # Independent OLS fits check the actual covariate-adjusted statistics.
        for j in range(2):
            fitted = sm.OLS(x[:, j], sm.add_constant(z)).fit()
            np.testing.assert_allclose(abs(fitted.tvalues[0]), fit['t'][j], rtol=1e-12, atol=1e-12)
        rng = np.random.default_rng(20261130)
        signs = rng.choice([-1., 1.], size=(32, len(people)))
        observed_null = age_sex.signed_statistics(fit, signs)
        x_design = sm.add_constant(z)
        null_fit = x-fit['null_resid']
        for k, sign in enumerate(signs):
            y_null = null_fit + sign[:, None]*fit['null_resid']
            explicit = [abs(sm.OLS(y_null[:, j], x_design).fit().tvalues[0]) for j in range(2)]
            np.testing.assert_allclose(observed_null[k], explicit, rtol=1e-10, atol=1e-10)
        validation[contrast] = dict(all_unadjusted_signs_independently_verified=2**len(people), adjusted_null_refits_verified=64)
        for j, metric in enumerate(METRICS):
            for adjusted in [False, True]:
                se = fit['se'][j] if adjusted else stats.sem(x[:, j])
                df = fit['df'] if adjusted else len(x)-1
                width = stats.t.ppf(.975, df)*se
                rows.append(dict(contrast=contrast, metric=metric, adjustment='age_sex' if adjusted else 'none', n=len(x), n_tests=2,
                                 estimate=x[:, j].mean(), ci_low=x[:, j].mean()-width, ci_high=x[:, j].mean()+width,
                                 p_uncorrected=float(adjusted_p[j] if adjusted else p[j]),
                                 p_maxT2=float(adjusted_corrected[0][j] if adjusted else corrected[j]),
                                 n_negative=int((x[:, j]<0).sum()), n_positive=int((x[:, j]>0).sum())))
            for i, person in enumerate(people):
                person_rows.append(dict(subject=person, contrast=contrast, metric=metric, change=x[i, j]))
    decomposition = []
    for (person, site), block in regional.groupby(['subject', 'site']):
        before = block.loc[block.task.eq('restpre')].set_index('roi').sort_index()
        after = block.loc[block.task.eq('restpost')].set_index('roi').sort_index()
        np.testing.assert_array_equal(before.index, after.index)
        member = before.network.eq('FPN').to_numpy()
        sp, rp = before.synergy_rank.to_numpy(), before.redundancy_rank.to_numpy()
        sa, ra = after.synergy_rank.to_numpy(), after.redundancy_rank.to_numpy()
        count = lambda s, r: int(((s < r) & member).sum())
        b00, b01, b10, b11 = count(sp, rp), count(sp, ra), count(sa, rp), count(sa, ra)
        red_contribution = .5*((b01-b00)+(b11-b10))
        syn_contribution = .5*((b10-b00)+(b11-b01))
        assert red_contribution+syn_contribution == b11-b00
        assert b00 == counts.loc[(person, site, 'restpre')] and b11 == counts.loc[(person, site, 'restpost')]
        decomposition.append(dict(subject=person, site=site, broadcasters_change=b11-b00,
                                  redundancy_rank_contribution=red_contribution, synergy_rank_contribution=syn_contribution))
    results = pd.DataFrame(rows)
    results.to_csv(OUT/'fpn_participation_tests.csv', index=False)
    pd.DataFrame(person_rows).to_csv(OUT/'participant_contrasts.csv', index=False)
    dec = pd.DataFrame(decomposition)
    dec.to_csv(OUT/'mechanical_role_decomposition.csv', index=False)
    dec.groupby('site').mean(numeric_only=True).to_csv(OUT/'mechanical_role_decomposition_means.csv')
    assert hashes == {str(p.relative_to(ROOT)): digest(p) for p in paths}
    validation['inputs_unchanged'] = True
    validation['mechanical_contributions_sum_to_observed_role_change'] = True
    (OUT/'verification.json').write_text(json.dumps(validation, indent=2)+'\n', encoding='utf-8')
    print(results.to_string(index=False))
    print('\nDescriptive classification arithmetic (not mediation):')
    print(dec.groupby('site').mean(numeric_only=True).to_string())


if __name__ == '__main__':
    main()
