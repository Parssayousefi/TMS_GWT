"""Age/sex sensitivity on saved participant contrasts, without reprocessing signals."""
import analyse_ds001927_focused_followup as follow
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

role = follow.role
OUT = role.r.ROOT / 'output/ds001927_age_sex_20261130'
SPEC = role.r.PROV / 'age_sex_followup_20261130.json'


def fit_changes(y, nuisance):
    y = np.asarray(y, float)
    z = np.asarray(nuisance, float)
    if y.ndim != 2 or z.ndim != 2 or len(y) != len(z):
        raise ValueError('Expected aligned participant-by-variable arrays')
    if not np.isfinite(y).all() or not np.isfinite(z).all():
        raise ValueError('Incomplete model inputs')
    if z.shape[1] and not np.allclose(z.mean(0), 0, atol=1e-12):
        raise ValueError('Nuisance covariates must be centered on the analysis cohort')
    x = np.column_stack([np.ones(len(y)), z])
    if np.linalg.matrix_rank(x) != x.shape[1]:
        raise ValueError('Rank-deficient demographic design')
    df = len(y) - x.shape[1]
    if df < 3:
        raise ValueError('Insufficient residual degrees of freedom')
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    resid = y - x @ beta
    inverse = np.linalg.inv(x.T @ x)
    leverage = np.einsum('ij,jk,ik->i', x, inverse, x)
    if np.any(leverage >= 1 - 1e-12):
        raise ValueError('Unit leverage prevents robust variance estimation')
    se = np.sqrt((resid**2).sum(0) / df * inverse[0, 0])
    influence = x @ inverse[:, 0]
    se_hc3 = np.sqrt(((resid / (1 - leverage[:, None]))**2 * influence[:, None]**2).sum(0))
    q = np.linalg.qr(z, mode='reduced')[0] if z.shape[1] else np.empty((len(y), 0))
    null_resid = y - q @ (q.T @ y)
    def tstat(estimate, uncertainty):
        with np.errstate(divide='ignore', invalid='ignore'):
            value = np.abs(estimate) / uncertainty
        return np.where((estimate == 0) & (uncertainty == 0), 0., value)
    t = tstat(beta[0], se)
    t_hc3 = tstat(beta[0], se_hc3)
    np.testing.assert_allclose(beta[0], y.mean(0), atol=1e-12, rtol=1e-12)
    return dict(x=x, beta=beta, resid=resid, null_resid=null_resid, q=q, df=df,
                leverage=leverage, se=se, se_hc3=se_hc3, t=t, t_hc3=t_hc3,
                p_parametric=2*stats.t.sf(t, df), p_hc3=2*stats.t.sf(t_hc3, df))


def signed_statistics(fit, signs):
    """OLS intercept t for full refits of H_Z Y + S R_Z Y."""
    e = fit['null_resid']
    n = len(e)
    sums = signs @ e
    norms = (e**2).sum(0)
    rss = norms[None, :] - sums**2/n
    for column in fit['q'].T:
        rss -= (signs @ (column[:, None] * e))**2
    tolerance = 128*np.finfo(float).eps*norms[None, :]
    if np.any(rss < -np.maximum(tolerance, 1e-15)):
        raise ArithmeticError('Negative residual sum of squares beyond rounding tolerance')
    rss = np.where(rss <= tolerance, 0., rss)
    with np.errstate(divide='ignore', invalid='ignore'):
        result = np.abs(sums/n) / np.sqrt(rss/(fit['df']*n))
    return np.where((sums == 0) & (rss == 0), 0., result)


def max_t_adjusted(y, nuisance, families, chunk=8192, progress=False):
    fit = fit_changes(y, nuisance)
    n, k = y.shape
    total = 2**(n-1)
    counts = np.zeros(k, np.int64)
    family_counts = [np.zeros(len(indices), np.int64) for indices in families]
    for start in range(0, total, chunk):
        codes = np.arange(start, min(start+chunk, total), dtype=np.uint32)
        signs = np.column_stack([np.ones(len(codes)),
            2*((codes[:, None] >> np.arange(n-1, dtype=np.uint32)) & 1).astype(float)-1])
        null = signed_statistics(fit, signs)
        counts += (null >= fit['t'][None, :]-1e-10).sum(0)
        for i, indices in enumerate(families):
            maximum = null[:, indices].max(1)
            family_counts[i] += (maximum[:, None] >= fit['t'][indices][None, :]-1e-10).sum(0)
        if progress and (start == 0 or start % max(chunk, total//8) == 0):
            print(f'Covariate-aware sign patterns: {min(start+chunk,total):,}/{total:,}', flush=True)
    return fit, counts/total, [v/total for v in family_counts]


def collect(people):
    paths = [role.SOURCE/'scan_metrics.csv', role.SOURCE/'site_contrast_results.csv',
             role.OUT/'scan_role_metrics.csv', role.OUT/'role_site_contrasts.csv',
             follow.OUT/'focused_role_tests.csv',
             follow.OUT/'verification/secondary_sensitivity_scan_roles.csv',
             follow.OUT/'verification/secondary_sensitivity_tests.csv',
             follow.OUT/'outside_information_scan_metrics.csv', follow.OUT/'outside_information_tests.csv']
    loaded = [pd.read_csv(p, float_precision='round_trip') for p in paths]
    pid_scans, pid_results, role_scans, broad, focused, sens_scans, sens, info_scans, info_results = loaded
    all_roles = pd.concat([role_scans, sens_scans], ignore_index=True)
    records, arrays, array_indices, families = [], [], {}, []

    def add(source, variant, contrast, family, block, values, sites, metrics):
        indices = []
        for j, (_, old) in enumerate(block.iterrows()):
            v = np.asarray(values[:, j], dtype=np.float64)
            if len(v) != 21 or not np.isfinite(v).all() or int(old.n) != 21:
                raise ValueError('Analysis sample changed or incomplete')
            np.testing.assert_allclose(v.mean(), old.estimate, atol=1e-12, rtol=1e-12)
            key = v.tobytes()
            if key not in array_indices:
                array_indices[key] = len(arrays)
                arrays.append(v)
            index = array_indices[key]
            indices.append(index)
            records.append(dict(source=source, variant=variant, contrast=contrast, family=family,
                site=sites[j], metric=metrics[j], y_index=index, family_index=len(families), n=21,
                n_tests=len(block), original_estimate=float(old.estimate),
                original_p=float(old.p_exact), original_p_fwer=float(old.p_fwer)))
        if not (block.n_tests == len(block)).all():
            raise ValueError('Correction family changed')
        families.append(np.asarray(indices, int))

    for family, block in pid_results.groupby('family', sort=False):
        endpoints = list(zip(block.site, block.metric))
        lag = int(block.lag.iloc[0])
        values = role.pid.contrasts(pid_scans, people, endpoints, lag)
        add('original_pid', 'lag'+str(lag), 'site_minus_ctr', family, block,
            values, block.site.tolist(), block.metric.tolist())
    for (variant, family), block in broad.groupby(['variant','family'], sort=False):
        subset = role_scans[role_scans.variant.eq(variant)]
        endpoints = list(zip(block.site, block.metric))
        values = role.pid.contrasts(subset, people, endpoints, int(subset.lag.iloc[0]))
        add('original_roles', variant, 'site_minus_ctr', family, block,
            values, block.site.tolist(), block.metric.tolist())
    for source, table, scans, grouping in [
        ('focused_roles', pd.concat([focused, sens], ignore_index=True), all_roles,
         ['variant','contrast','family']),
        ('outside_information', info_results.assign(family='outside_three'), info_scans,
         ['variant','contrast','family']),
    ]:
        for (variant, contrast, family), block in table.groupby(grouping, sort=False):
            subset = scans[scans.variant.eq(variant)]
            values, sites, metrics = [], [], []
            for name in block.metric:
                site, metric = name.split('__', 1) if '__' in name else ('fro', name)
                delta = follow.changes(subset, people, site, [metric]).ravel()
                if contrast != 'fro_post_minus_pre':
                    delta -= follow.changes(subset, people, 'ctr', [metric]).ravel()
                values.append(delta); sites.append(site); metrics.append(metric)
            add(source, variant, contrast, family, block, np.column_stack(values), sites, metrics)
    return pd.DataFrame(records), np.column_stack(arrays), families, paths


def validate_actual(y, z, fit):
    maximum = 0.
    for j in range(y.shape[1]):
        ols = sm.OLS(y[:, j], fit['x']).fit()
        robust = sm.OLS(y[:, j], fit['x']).fit(cov_type='HC3', use_t=True)
        np.testing.assert_allclose(fit['beta'][:, j], ols.params, atol=1e-11, rtol=1e-11)
        np.testing.assert_allclose(fit['se'][j], ols.bse[0], atol=1e-12, rtol=1e-11)
        np.testing.assert_allclose(fit['se_hc3'][j], robust.bse[0], atol=1e-12, rtol=1e-11)
        maximum = max(maximum, float(np.max(abs(fit['beta'][:,j]-ols.params))))
    # Independent full refits for selected actual sign patterns, including identity.
    rng = np.random.default_rng(20261130)
    signs = np.vstack([np.ones(len(y)), -np.ones(len(y)), rng.choice([-1.,1.], (30,len(y)))])
    actual = signed_statistics(fit, signs)
    prediction = y-fit['null_resid']
    errors = []
    for i, pattern in enumerate(signs):
        shuffled = prediction + pattern[:, None]*fit['null_resid']
        b = np.linalg.lstsq(fit['x'], shuffled, rcond=None)[0]
        e = shuffled-fit['x']@b
        se = np.sqrt((e**2).sum(0)/fit['df']/len(y))
        with np.errstate(divide='ignore',invalid='ignore'):
            expected = np.abs(b[0])/se
        expected = np.where((b[0]==0)&(se==0),0,expected)
        np.testing.assert_allclose(actual[i], expected, atol=1e-9, rtol=1e-9)
        errors.append(float(np.max(abs(actual[i]-expected))))
    return dict(statsmodels_checked_columns=y.shape[1], maximum_coefficient_error=maximum,
                explicit_signed_refits=32, maximum_signed_t_error=max(errors))


def main():
    OUT.mkdir(exist_ok=False)
    freeze = role.queue.read(role.pid.FREEZE)
    people = freeze['participants']['primary']
    for name in ('secondary','strict'):
        if freeze['participants'][name] != people:
            raise ValueError('Separate cohort designs needed; do not silently reuse means')
    path = role.r.ROOT/'data/ds001927/participants.tsv'
    demo = pd.read_csv(path, sep='\t')
    if demo.participant_id.duplicated().any():
        raise ValueError('Duplicate demographic identities')
    demo['subject'] = demo.participant_id.str.removeprefix('sub-')
    demo = demo.set_index('subject').loc[people].copy()
    if demo[['age','sex']].isna().any().any() or not set(demo.sex).issubset({'M','F'}):
        raise ValueError('Missing or unrecognized demographic values')
    demo['male'] = demo.sex.eq('M').astype(float)
    demo['age_centered'] = demo.age-demo.age.mean()
    demo['male_centered'] = demo.male-demo.male.mean()
    z = demo[['age_centered','male_centered']].to_numpy(float)
    demo.to_csv(OUT/'analysis_demographics.csv', index=True)
    rows, y, families, source_paths = collect(people)
    source_paths += [path, SPEC, role.pid.FREEZE, __file__]
    source_hashes = {str(p):role.r.sha(p) for p in source_paths}
    role.r.save(OUT/'manifest.json', dict(started_utc=role.r.now(), specification=role.queue.read(SPEC),
        source_sha256=source_hashes, participants=people, mean_age=float(demo.age.mean()),
        sex_counts=demo.sex.value_counts().to_dict(), distinct_contrasts=y.shape[1],
        result_rows=len(rows), correction_families=len(families)))
    pd.DataFrame(y,index=people,columns=['y'+str(i) for i in range(y.shape[1])]).to_csv(
        OUT/'participant_contrasts.csv',index_label='subject')
    rows.to_csv(OUT/'contrast_and_family_inventory.csv', index=False)
    print(f'Adjusted analysis: {len(people)} people, {y.shape[1]} distinct contrasts, {len(families)} families', flush=True)
    fit, p, corrected = max_t_adjusted(y, z, families, progress=True)
    validation = validate_actual(y, z, fit)
    multiplier = stats.t.ppf(.975, fit['df'])
    ci = multiplier*fit['se']; ci_hc3=multiplier*fit['se_hc3']
    denominator = ((y-y.mean(0))**2).sum(0)
    with np.errstate(divide='ignore', invalid='ignore'):
        r2 = 1-(fit['resid']**2).sum(0)/denominator
    for name, values in dict(estimate=fit['beta'][0], age_slope=fit['beta'][1],
            male_minus_female_slope=fit['beta'][2], se=fit['se'],
            ci_low=fit['beta'][0]-ci, ci_high=fit['beta'][0]+ci,
            p_adjusted=p, p_parametric=fit['p_parametric'], p_hc3=fit['p_hc3'],
            se_hc3=fit['se_hc3'], ci_low_hc3=fit['beta'][0]-ci_hc3,
            ci_high_hc3=fit['beta'][0]+ci_hc3, r_squared=r2).items():
        rows[name] = values[rows.y_index]
    rows['df_residual'] = fit['df']
    for i, indices in enumerate(families):
        selected = rows.family_index.eq(i)
        rows.loc[selected,'p_fwer_adjusted'] = corrected[i]
        rows.loc[selected,'p_holm_parametric'] = multipletests(fit['p_parametric'][indices], method='holm')[1]
        rows.loc[selected,'p_holm_hc3'] = multipletests(fit['p_hc3'][indices], method='holm')[1]
    if (rows.p_fwer_adjusted < rows.p_adjusted-1e-12).any():
        raise ValueError('Family correction must not lower a p-value')
    rows['original_supported'] = rows.original_p_fwer.lt(.05)
    rows['age_sex_supported'] = rows.p_fwer_adjusted.lt(.05)
    rows.to_csv(OUT/'age_sex_results.csv', index=False)
    demo['leverage'] = fit['leverage']
    demo.to_csv(OUT/'analysis_demographics.csv', index=True)
    for source, digest in source_hashes.items():
        if role.r.sha(source) != digest:
            raise ValueError('Input changed during analysis: '+source)
    role.r.save(OUT/'completion.json', dict(completed_utc=role.r.now(), validation=validation,
        n=21, df_residual=fit['df'], sign_patterns=2**21, unique_absolute_patterns=2**20,
        inference='Freedman-Lane sign flips, exhaustive enumeration; approximate nuisance-adjusted inference',
        maximum_leverage=float(fit['leverage'].max()),
        maximum_mean_estimate_change=float(abs(rows.estimate-rows.original_estimate).max()),
        output_sha256={p.name:role.r.sha(p) for p in OUT.iterdir() if p.is_file()}))
    print(rows.loc[rows.original_supported | rows.age_sex_supported,
        ['source','variant','contrast','family','site','metric','estimate','original_p_fwer','p_fwer_adjusted','p_holm_hc3']].to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
