"""Prepare manuscript figures and audited summaries from frozen scalar results.

No imaging, PID, role inference or reference-cohort analysis is rerun.
"""
from pathlib import Path
import hashlib
import json
import shutil

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'manuscript/ds001927_brief_report/20261130'
FIG = OUT / 'figures'
DATA = OUT / 'supplementary_data'
for p in (OUT, FIG, DATA):
    p.mkdir(parents=True, exist_ok=True)

paths = {
    'focused_roles': 'output/ds001927_focused_followup_20261130/focused_role_tests.csv',
    'scan_roles': 'output/ds001927_workspace_roles_20261129/scan_role_metrics.csv',
    'original_role_inventory': 'output/ds001927_workspace_roles_20261129/role_site_contrasts.csv',
    'pid_inventory': 'output/ds001927_pid_20261128/site_contrast_results.csv',
    'age_sex_inventory': 'output/ds001927_age_sex_20261130/age_sex_results.csv',
    'fpn_participation': 'output/ds001927_fpn_participation_20261130/fpn_participation_tests.csv',
    'fpn_scans': 'output/ds001927_fpn_participation_20261130/scan_fpn_participation.csv',
    'role_components': 'output/ds001927_fpn_participation_20261130/mechanical_role_decomposition_means.csv',
    'workspace_composition': 'output/ds001927_focused_followup_20261130/workspace_network_composition.csv',
    'workspace_dice': 'output/ds001927_focused_followup_20261130/ties_and_dice/workspace_dice_comparisons.csv',
}
tables = {k: pd.read_csv(ROOT / p) for k, p in paths.items()}
hashes = {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in paths.values()}
for name, frame in tables.items():
    frame.to_csv(DATA / (name + '.csv'), index=False)

focus = tables['focused_roles'].query("variant == 'primary50_lag1' and family == 'roles_four'")
scan = tables['scan_roles'].query("variant == 'primary50_lag1'").copy()
assert scan.subject.nunique() == 21 and len(scan) == 84
assert scan.n_FPN.eq(35).all() and scan.n_DAN.eq(11).all()
assert not scan.duplicated(['subject', 'site', 'task']).any()

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.linewidth': 1.1, 'lines.linewidth': 2,
                     'savefig.facecolor': 'white', 'axes.labelsize': 10,
                     'pdf.fonttype': 42, 'ps.fonttype': 42})
BLUE, PURPLE, GRAY = '#176784', '#8B4B91', '#AFB5BC'

def save(fig, stem):
    fig.savefig(FIG / f'{stem}.png', dpi=400, bbox_inches='tight', pad_inches=.12)
    fig.savefig(FIG / f'{stem}.pdf', bbox_inches='tight', pad_inches=.12)
    with Image.open(FIG / f'{stem}.png') as im:
        im.convert('RGB').save(FIG / f'{stem}.tiff', compression='tiff_lzw', dpi=(400, 400))
    plt.close(fig)

# Individual observations and exact same people at both sites.
fig, axes = plt.subplots(2, 2, figsize=(7.1, 6.3), sharey='row')
for row, metric in enumerate(['broadcasters_FPN', 'gateways_FPN']):
    for col, site in enumerate(['fro', 'ctr']):
        ax = axes[row, col]
        wide = scan.query('site == @site').pivot(index='subject', columns='task', values=metric)
        color = BLUE if site == 'fro' else PURPLE
        offsets = np.linspace(-.06, .06, len(wide))
        for j, (_, vals) in enumerate(wide.iterrows()):
            ax.plot(np.array([0, 1]) + offsets[j], vals[['restpre', 'restpost']],
                    color=GRAY, alpha=.65, lw=1, zorder=1)
            ax.scatter(np.array([0, 1]) + offsets[j], vals[['restpre', 'restpost']],
                       color=color, s=17, alpha=.65, zorder=2)
        means = wide[['restpre', 'restpost']].mean()
        ax.plot([0, 1], means, color='black', marker='D', markersize=6, lw=2.5, zorder=4)
        ax.set_xticks([0, 1], ['Before', 'After'])
        ax.set_xlim(-.20, 1.20)
        ax.set_title(('Frontal' if site == 'fro' else 'Control') + ' stimulation', fontsize=11, pad=27)
        ax.text(-.17, 1.08, chr(65 + row * 2 + col), transform=ax.transAxes, fontsize=13, weight='bold')
        if col == 0:
            ax.set_ylabel('FPN ' + ('broadcasters' if row == 0 else 'gateways') + '\n(number of regions)')
        delta = float((wide.restpost - wide.restpre).mean())
        ax.text(.5, 1.015, f'Mean change {delta:+.2f}', transform=ax.transAxes, fontsize=9, ha='center', va='bottom')
        ax.set_ylim((-1, 36) if row == 0 else (-1, 29))
fig.subplots_adjust(hspace=.36, wspace=.28, left=.12, right=.98, bottom=.07, top=.92)
save(fig, 'Figure_1_individual_FPN_roles')

# Two contrasts are displayed side by side, never confused with one another.
fig, axes = plt.subplots(1, 2, figsize=(7.1, 4.25), sharey=True)
metrics = ['broadcasters_FPN', 'gateways_FPN', 'broadcasters_DAN', 'gateways_DAN']
labels = ['FPN broadcasters', 'FPN gateways', 'DAN broadcasters', 'DAN gateways']
for j, (contrast, title, color) in enumerate([
    ('fro_post_minus_pre', 'Frontal post minus pre', BLUE),
    ('fro_minus_ctr', 'Frontal change minus\ncontrol change', PURPLE),
]):
    ax = axes[j]
    ax.axvline(0, color='#777777', ls='--', lw=1.5)
    for i, metric in enumerate(metrics):
        r = focus.query('contrast == @contrast and metric == @metric')
        assert len(r) == 1
        r = r.iloc[0]
        ax.errorbar(r.estimate, i, xerr=[[r.estimate-r.ci_low], [r.ci_high-r.estimate]],
                    fmt='o', color=color, capsize=4, lw=2, markersize=6)
        ax.text(.97, i-.28, 'p = '+f'{r.p_fwer:.3f}'.lstrip('0'), transform=ax.get_yaxis_transform(),
                ha='right', va='center', fontsize=9)
    ax.set_yticks(range(4), labels)
    ax.set_ylim(3.6, -.65)
    ax.set_xlim(-5.5, 5.2)
    ax.set_title(title, fontsize=11, pad=14)
    ax.set_xlabel('Change in region count\n(marginal 95% CI)')
    ax.text(-.08, 1.13, chr(65+j), transform=ax.transAxes, fontsize=13, weight='bold')
fig.subplots_adjust(left=.24, right=.99, top=.81, bottom=.20, wspace=.18)
save(fig, 'Figure_2_focused_role_contrasts')

# Reference composition on the same eligible atlas graph; no new hypothesis test.
comp = tables['workspace_composition']
print('Composition conditions', comp.condition.unique().tolist())
base = comp.query("coverage == 'primary50' and condition == 'baseline_mean'").set_index('network')
ref = comp.query("coverage == 'primary50' and condition == 'frozen_hcp'").set_index('network')
if ref.empty:
    # The comparison table itself records exact eligible and reference counts.
    d = tables['workspace_dice'].query("coverage == 'primary50' and comparison == 'baseline_mean_vs_frozen_hcp' and network != 'ALL'").set_index('network')
    ref = pd.DataFrame({'percent_network_in_workspace':100*d.right_regions/d.eligible_regions})
order = ['VIS','SMN','DAN','VAN','LIM','FPN','DMN','SUB']
fig, ax = plt.subplots(figsize=(7.1, 3.7))
x = np.arange(len(order))
ax.bar(x-.18, ref.loc[order,'percent_network_in_workspace'], .34, label='Fixed HCP reference', color=PURPLE)
ax.bar(x+.18, base.loc[order,'percent_network_in_workspace'], .34, label='TMS baseline estimate', color=BLUE)
ax.set_xticks(x, order)
ax.set_ylim(0, 108)
ax.set_ylabel('Eligible network regions\nassigned to workspace (%)')
ax.legend(loc='upper center', bbox_to_anchor=(.5, 1.23), ncol=2, frameon=False, fontsize=9)
fig.subplots_adjust(left=.13, right=.98, top=.82, bottom=.14)
save(fig, 'Figure_S1_workspace_composition')

# Check displayed means against already verified contrasts.
verification = {}
for metric in metrics:
    wide = scan.pivot(index='subject', columns=['site','task'], values=metric)
    fro = wide[('fro','restpost')] - wide[('fro','restpre')]
    ctr = wide[('ctr','restpost')] - wide[('ctr','restpre')]
    for contrast, vec in [('fro_post_minus_pre',fro),('fro_minus_ctr',fro-ctr)]:
        result = focus.query('contrast == @contrast and metric == @metric').iloc[0]
        np.testing.assert_allclose(vec.mean(),result.estimate, atol=1e-12)
        ci = stats.t.interval(.95, len(vec)-1, loc=vec.mean(), scale=stats.sem(vec))
        np.testing.assert_allclose(ci,[result.ci_low,result.ci_high],atol=1e-10)
        verification[contrast+'__'+metric] = {'mean':float(vec.mean()),'ci':list(ci),'p_maxT4':float(result.p_fwer)}

fpn = tables['fpn_scans']
component_means = fpn.groupby(['site','task'])[['redundancy_pc','synergy_pc']].mean()
component_means.to_csv(DATA/'fpn_component_condition_means.csv')
dem = pd.read_csv(ROOT/'output/ds001927_age_sex_20261130/analysis_demographics.csv')
summary={'n':len(dem),'age_mean':float(dem.age.mean()),'age_sd':float(dem.age.std()),
         'sex_counts':dem.sex.value_counts().to_dict(),'role_results':verification,
         'source_sha256':hashes,'no_pipeline_or_inferential_reruns':True}
(OUT/'asset_receipt.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
for p,digest in hashes.items():
    assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==digest
print(json.dumps({k:v for k,v in summary.items() if k!='source_sha256'},indent=2))
