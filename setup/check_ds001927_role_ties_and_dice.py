"""Account for exact role-rank ties and describe workspace spatial overlap."""
import analyse_ds001927_focused_followup as follow
import itertools
import numpy as np
import pandas as pd

role = follow.role
OUT = follow.OUT / 'ties_and_dice'


def overlap(left, right):
    left, right = np.asarray(left, bool), np.asarray(right, bool)
    if left.shape != right.shape:
        raise ValueError('Overlap requires an identical eligible atlas universe')
    shared = int((left & right).sum())
    a, b = int(left.sum()), int(right.sum())
    return dict(left_regions=a, right_regions=b, shared_regions=shared,
                dice=2 * shared / (a + b) if a + b else np.nan)


def main():
    OUT.mkdir(exist_ok=True)
    scans = pd.read_csv(role.OUT / 'scan_role_metrics.csv', float_precision='round_trip')
    primary = scans[scans.variant.eq('primary50_lag1')]
    people = role.queue.read(role.pid.FREEZE)['participants']['primary']
    ref = role.publication.load_reference(role.r.ROOT)
    tie_rows = []
    for site, network in itertools.product(('fro', 'ctr'), ('FPN', 'DAN')):
        metrics = ['gateways_' + network, 'broadcasters_' + network, 'ties_' + network]
        delta = follow.changes(primary, people, site, metrics)
        np.testing.assert_array_equal(delta.sum(1), np.zeros(len(people)))
        for subject, (g, b, t) in zip(people, delta):
            tie_rows.append(dict(subject=subject, site=site, network=network,
                                 gateway_change=g, broadcaster_change=b, tie_change=t))
    ties = pd.DataFrame(tie_rows)
    ties.to_csv(OUT / 'participant_role_tie_identity.csv', index=False)
    ties.groupby(['site', 'network'])[['gateway_change', 'broadcaster_change', 'tie_change']].agg(
        ['sum', 'mean', 'std']).to_csv(OUT / 'role_tie_summary.csv')
    rows = []
    regions = pd.read_csv(follow.OUT / 'derived_workspace_regions.csv')
    def append(coverage, comparison, left, right, modules, interpretation):
        for i, network in [(-1, 'ALL'), *enumerate(role.publication.NETWORKS)]:
            select = np.ones(len(left), bool) if i == -1 else modules == i
            rows.append(dict(coverage=coverage, comparison=comparison, network=network,
                             eligible_regions=int(select.sum()), interpretation=interpretation,
                             **overlap(left[select], right[select])))
    for coverage, block in regions.groupby('coverage'):
        matrices = block.pivot(index='roi', columns='condition', values='tms_workspace').sort_index()
        labels = matrices.index.to_numpy() - 1
        hcp = ref['workspace'][labels]
        modules = ref['modules'][labels]
        masks = {c:matrices[c].to_numpy(bool) for c in matrices}
        for condition, mask in masks.items():
            append(coverage, condition + '_vs_frozen_hcp', mask, hcp, modules,
                   'Workspace membership on identical covered atlas regions')
        for site in ('fro', 'ctr'):
            append(coverage, site + '_pre_vs_post', masks[site + '_restpre'],
                   masks[site + '_restpost'], modules, 'Descriptive overlap, not a test of stability')
        append(coverage, 'fro_pre_vs_ctr_pre', masks['fro_restpre'], masks['ctr_restpre'],
               modules, 'Different pretreatment visits, same participants')
        # Only a qualified cortical comparison is possible from Luppi's published signed map.
        luppi = np.asarray(role.queue.read(follow.OUT / 'literature/luppi_published_cortical_roles.json')['values']) != 0
        cortical = labels < 400
        append(coverage, 'tms_baseline_vs_frozen_hcp_cortical',
               masks['baseline_mean'][cortical], hcp[cortical], modules[cortical],
               'Identical covered cortical atlas universe; subcortex omitted for comparison with Luppi source')
        append(coverage, 'tms_baseline_vs_luppi_nonzero_role_map_cortical',
               masks['baseline_mean'][cortical], luppi[labels[cortical]], modules[cortical],
               'Provisional: nonzero published cortical roles; zeros/ties and atlas row order caveat')
    append('cortical400', 'yousefi_frozen_vs_luppi_nonzero_role_map_cortical',
           ref['workspace'][:400], luppi, ref['modules'][:400],
           'Provisional: nonzero published cortical roles; zeros/ties and atlas row order caveat')
    result = pd.DataFrame(rows)
    result.to_csv(OUT / 'workspace_dice_comparisons.csv', index=False)
    # Cross-check the baseline Dice already reported by the main extractor.
    expected = pd.read_csv(follow.OUT / 'derived_workspace_summary.csv')
    for coverage in ('primary50', 'primary80'):
        old = expected.query("coverage==@coverage and condition=='baseline_mean'").iloc[0]
        new = result.query("coverage==@coverage and comparison=='baseline_mean_vs_frozen_hcp' and network=='ALL'").iloc[0]
        np.testing.assert_allclose(new.dice, old.dice, atol=1e-15, rtol=0)
    role.r.save(OUT / 'completion.json', dict(completed_utc=role.r.now(), script_sha256=role.r.sha(__file__),
        fixed_network_role_identity_passed=True, no_role_redefinition=True,
        dice_method='2 * intersection / (size A + size B), identical eligible parcels only',
        source_sha256={str(p):role.r.sha(p) for p in [role.OUT/'scan_role_metrics.csv',
                         follow.OUT/'derived_workspace_regions.csv',
                         follow.OUT/'literature/luppi_published_cortical_roles.json']},
        output_sha256={p.name:role.r.sha(p) for p in OUT.iterdir()
                       if p.is_file() and p.name != 'completion.json'}))
    print(ties.groupby(['site','network'])[['gateway_change','broadcaster_change','tie_change']].mean().to_string())
    print(result.query("network=='ALL'")[["coverage","comparison","left_regions","right_regions","shared_regions","dice"]].to_string(index=False))


if __name__ == '__main__':
    main()
