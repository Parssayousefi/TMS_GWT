"""Independent inference checks and bounded sensitivity checks of the new candidates.

Read existing TMS atoms; never recalculate the frozen HCP/psychedelic results.
"""
import analyse_ds001927_focused_followup as follow
import itertools
import json
import numpy as np
import pandas as pd

role = follow.role
OUT = follow.OUT / 'verification'


def joint(block, people, metrics):
    control = follow.changes(block, people, 'ctr', metrics)
    return np.column_stack([
        follow.changes(block, people, site, metrics) - control
        for site in ('fro', 'occ')
    ])


def audit_existing(freeze):
    scans = pd.read_csv(role.OUT / 'scan_role_metrics.csv', float_precision='round_trip')
    results = pd.read_csv(follow.OUT / 'focused_role_tests.csv', float_precision='round_trip')
    checks = []
    for variant, contrast, family in [
        ('primary50_lag1', 'fro_minus_ctr', 'roles_four'),
        ('primary50_lag1', 'fro_post_minus_pre', 'roles_four'),
        ('secondary50_lag1', 'joint_active_site_minus_ctr', 'gateways_two'),
        ('secondary50_lag1', 'joint_active_site_minus_ctr', 'roles_four'),
    ]:
        people = freeze['participants']['primary']
        block = scans[scans.variant.eq(variant)]
        metrics = follow.FOCUSED[family]
        if contrast.startswith('joint'):
            x = joint(block, people, metrics)
            names = [s + '__' + m for s in ('fro', 'occ') for m in metrics]
        else:
            x = follow.changes(block, people, 'fro', metrics)
            if contrast == 'fro_minus_ctr':
                x -= follow.changes(block, people, 'ctr', metrics)
            names = metrics
        expected = results.query('variant==@variant and contrast==@contrast and family==@family').set_index('metric').loc[names]
        p, adjusted = role.independent_max_t(x)
        np.testing.assert_array_equal(p, expected.p_exact.to_numpy())
        np.testing.assert_array_equal(adjusted, expected.p_fwer.to_numpy())
        np.testing.assert_allclose(x.mean(0), expected.estimate, atol=1e-14, rtol=0)
        checks.append(dict(variant=variant, contrast=contrast, family=family,
                           all_p_values_exact=True, n_patterns=2**len(x)))
        print('Independent exact audit passed:', variant, contrast, family, flush=True)
    return scans, checks


def secondary_sensitivities(freeze, reference, original):
    people = freeze['participants']['secondary']
    pairs = np.load(role.SOURCE / 'pairs_original_zero_based.npy')
    rows, hashes = [], {}
    for variant, coverage, lag in [
        ('secondary80_lag1', 'secondary80', 1),
        ('secondary50_lag2', 'secondary50', 2),
    ]:
        labels = np.array(freeze['parcels_one_based'][coverage]) - 1
        modules, workspace = reference['modules'][labels], reference['workspace'][labels]
        for subject, site, task in itertools.product(people, role.r.SITES, role.r.TASKS):
            path = role.SOURCE / 'atoms' / f'dataset-ds001927_sub-{subject}_ses-{site}_task-{task}_run-1_lag{lag}.npz'
            hashes[str(path)] = role.r.sha(path)
            with np.load(path) as atom:
                syn = role.region_matrix(atom['synergy'], pairs, labels)
                red = role.region_matrix(atom['redundancy'], pairs, labels)
            metrics, _ = role.role_metrics(syn, red, modules, workspace, labels)
            rows.append(dict(variant=variant, subject=subject, site=site, task=task,
                             lag=lag, n_regions=len(labels), **metrics))
        print('Extracted sensitivity:', variant, 'parcels', len(labels),
              'workspace', int(workspace.sum()), flush=True)
    scans = pd.DataFrame(rows)
    scans.to_csv(OUT / 'secondary_sensitivity_scan_roles.csv', index=False)
    tests = []
    for variant, block in scans.groupby('variant'):
        for family, metrics in follow.FOCUSED.items():
            names = [s + '__' + m for s in ('fro', 'occ') for m in metrics]
            tests += follow.summarize(joint(block, people, metrics), names,
                                     dict(variant=variant, family=family,
                                          contrast='joint_active_site_minus_ctr'))
    pd.DataFrame(tests).to_csv(OUT / 'secondary_sensitivity_tests.csv', index=False)
    # Every omission is displayed, with no outcome-based exclusions.
    omissions = []
    block = original[original.variant.eq('secondary50_lag1')]
    metrics = follow.FOCUSED['gateways_two']
    x = joint(block, people, metrics)
    names = [s + '__' + m for s in ('fro', 'occ') for m in metrics]
    for i, subject in enumerate(people):
        omitted = np.delete(x, i, axis=0)
        omissions += follow.summarize(omitted, names, dict(omitted_subject=subject))
    pd.DataFrame(omissions).to_csv(OUT / 'secondary_gateway_all_omissions.csv', index=False)
    role.r.save(OUT / 'sensitivity_atom_hashes.json', hashes)
    return pd.DataFrame(tests)


def published_comparison(reference):
    """Summarize published map values, not the source HCP interaction matrices."""
    path = follow.OUT / 'literature/luppi_published_cortical_roles.json'
    source = role.queue.read(path)
    values = np.asarray(source['values'], float)
    if values.shape != (400,) or not np.isfinite(values).all():
        raise ValueError('Expected published cortical map of 400 finite values')
    comp = pd.read_csv(follow.OUT / 'workspace_network_composition.csv')
    rows = []
    for i, network in enumerate(role.publication.NETWORKS[:7]):
        eligible = reference['modules'][:400] == i
        def value(coverage, condition):
            r = comp[comp.coverage.eq(coverage) & comp.condition.eq(condition)
                     & comp.network.eq(network)].iloc[0]
            return int(r.workspace_regions), int(r.network_regions), float(r.percent_network_in_workspace)
        tms, tms_n, tms_pct = value('primary50', 'baseline_mean')
        hcp, hcp_n, hcp_pct = value('primary50', 'frozen_hcp_same_coverage')
        full, full_n, full_pct = value('full454', 'frozen_hcp_yousefi')
        luppi = int(((values != 0) & eligible).sum())
        rows.append(dict(network=network, tms_workspace=tms, tms_eligible=tms_n, tms_percent=tms_pct,
                         yousefi_matched_workspace=hcp, yousefi_matched_eligible=hcp_n, yousefi_matched_percent=hcp_pct,
                         yousefi_full_workspace=full, yousefi_full_eligible=full_n, yousefi_full_percent=full_pct,
                         luppi_nonzero_mapped_roles=luppi, luppi_cortical_denominator=int(eligible.sum()),
                         luppi_percent_mapped_roles=100 * luppi / eligible.sum()))
    pd.DataFrame(rows).to_csv(OUT / 'published_network_comparison.csv', index=False)
    role.r.save(OUT / 'published_comparison_notes.json', dict(
        source_sha256=role.r.sha(path), source=source,
        caution='Luppi signed published cortical role map is not a binary workspace mask. '
                'Zero-valued ties cannot be distinguished from absent membership. '
                'Network mapping assumes standard Schaefer-400 7-network row order as described in the methods. '
                'No subcortical entries are supplied. Do not report these as exact 454-region workspace percentages.',
        hcp_recalculated=False, psychedelic_data_used=False))


def main():
    OUT.mkdir(exist_ok=False)
    freeze = role.queue.read(role.pid.FREEZE)
    role.r.save(OUT / 'plan.json', dict(
        started_utc=role.r.now(), source_sha256=role.r.sha(__file__),
        reason='Check the new frontal-session and secondary occipital focused results before reporting.',
        sensitivity_variants=['secondary80_lag1', 'secondary50_lag2'],
        families=follow.FOCUSED, joint_sites=['fro', 'occ'],
        every_single_participant_omission=True, exclusions_changed=False,
        continuous_motion_covariate=False))
    scans, checks = audit_existing(freeze)
    reference = role.publication.load_reference(role.r.ROOT)
    tests = secondary_sensitivities(freeze, reference, scans)
    published_comparison(reference)
    role.r.save(OUT / 'completion.json', dict(completed_utc=role.r.now(), independent_checks=checks,
        output_sha256={p.name:role.r.sha(p) for p in OUT.iterdir() if p.is_file()}))
    print(tests.query("metric=='occ__gateways_DAN'")[['variant','family','estimate','p_exact','p_fwer']].to_string(index=False))


if __name__ == '__main__':
    main()
