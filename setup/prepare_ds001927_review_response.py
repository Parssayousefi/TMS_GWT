"""Bounded reviewer response from retained scalar outputs; no pipeline reruns.

Adds the requested within-frontal 16-role maxT inventory and descriptive motion
and coverage summaries. Does not fit a motion-adjusted outcome model.
"""
from pathlib import Path
import hashlib
import json
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
import pandas as pd
from scipy import stats
import run_ds001927_pid as pid
import run_ds001927_downstream as downstream

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'output/ds001927_review_response_20261130'
NETS=['VIS','SMN','DAN','VAN','LIM','FPN','DMN','SUB']
SOURCES={}

def tracked(relative):
    p=ROOT/relative
    SOURCES[p.relative_to(ROOT).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
    return p

def interval(values):
    a=np.asarray(values,float)
    half=stats.t.ppf(.975,len(a)-1)*a.std(ddof=1)/np.sqrt(len(a))
    return float(a.mean()),float(a.mean()-half),float(a.mean()+half)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    freeze=json.loads(tracked('PROVENANCE/ds001927_preprocessing_20261126/common_coverage_freeze_20261128.json').read_text())
    people=freeze['participants']['primary']
    changes=pd.read_csv(tracked('output/ds001927_workspace_roles_20261129/within_participant_role_changes.csv'))
    fro=changes.query("variant=='primary50_lag1' and site=='fro'").set_index('subject').loc[people]
    metrics=[role+'_'+net for net in NETS for role in ('gateways','broadcasters')]
    values=fro[[m+'_delta' for m in metrics]].to_numpy(float)
    assert values.shape==(21,16) and np.isfinite(values).all()
    raw,adj=pid.exact_max_t(values)
    broad=[]
    for i,m in enumerate(metrics):
        mean,low,high=interval(values[:,i])
        broad.append(dict(contrast='fro_post_minus_pre',metric=m,n=21,n_tests=16,
                          estimate=mean,ci_low=low,ci_high=high,p_exact=raw[i],p_fwer=adj[i]))
    broad=pd.DataFrame(broad)
    broad.to_csv(OUT/'frontal_broad_16_role_tests.csv',index=False)
    focused=pd.read_csv(tracked('output/ds001927_focused_followup_20261130/focused_role_tests.csv'))
    reference=focused.query("variant=='primary50_lag1' and family=='roles_four' and contrast=='fro_post_minus_pre'")
    joined=broad.merge(reference,on='metric',suffixes=('_broad','_focused'),validate='one_to_one')
    np.testing.assert_allclose(joined.p_exact_broad,joined.p_exact_focused,atol=1e-12,rtol=0)
    assert (joined.p_fwer_broad>=joined.p_fwer_focused-1e-12).all()
    sensitivity=focused.query("family=='roles_four' and metric=='broadcasters_FPN' and variant in ['primary50_lag1','primary80_lag1','primary50_lag2']").copy()
    assert len(sensitivity)==6
    sensitivity.to_csv(OUT/'fpn_existing_sensitivity_intervals.csv',index=False)

    # Read only the already-used retained-window QC summaries and verify identity.
    motion=[]
    for subject in people:
        p=tracked(downstream.qc_path(subject).relative_to(ROOT))
        assert hashlib.sha256(p.read_bytes()).hexdigest()==freeze['input_sha256'][str(p)]
        q=json.loads(p.read_text())
        for run in q['runs']:
            if run['session'] not in ('fro','ctr'):continue
            assert run['subject']=='sub-'+subject and run['run_motion_gate_pass']
            m=run['motion']
            motion.append(dict(subject=subject,site=run['session'],time=run['task'].replace('rest',''),
                               mean_fd_mm=m['mean_fd_mm'],high_fd_percent=100*m['fraction_fd_above_threshold_retained']))
    motion=pd.DataFrame(motion)
    assert len(motion)==84 and not motion.duplicated(['subject','site','time']).any()
    motion.to_csv(OUT/'motion_scan_summaries.csv',index=False)
    summary=motion.groupby(['site','time']).agg(n=('subject','size'),mean_fd_mm=('mean_fd_mm','mean'),
             sd_fd_mm=('mean_fd_mm','std'),mean_high_fd_percent=('high_fd_percent','mean'),
             sd_high_fd_percent=('high_fd_percent','std')).reset_index()
    summary.to_csv(OUT/'motion_condition_summary.csv',index=False)
    wide=motion.pivot(index='subject',columns=['site','time'],values='mean_fd_mm').loc[people]
    diagnostics=pd.DataFrame({'subject':people,'frontal_fd_change_mm':wide[('fro','post')]-wide[('fro','pre')],
        'control_fd_change_mm':wide[('ctr','post')]-wide[('ctr','pre')]})
    diagnostics['site_fd_contrast_mm']=diagnostics.frontal_fd_change_mm-diagnostics.control_fd_change_mm
    diagnostics['frontal_fpn_broadcaster_change']=fro.broadcasters_FPN_delta.to_numpy()
    ctr=changes.query("variant=='primary50_lag1' and site=='ctr'").set_index('subject').loc[people]
    diagnostics['site_fpn_broadcaster_contrast']=fro.broadcasters_FPN_delta.to_numpy()-ctr.broadcasters_FPN_delta.to_numpy()
    diagnostics.to_csv(OUT/'participant_motion_role_diagnostics.csv',index=False)
    diagnostic_results=[]
    for name,x,y in [('frontal','frontal_fd_change_mm','frontal_fpn_broadcaster_change'),
                     ('site','site_fd_contrast_mm','site_fpn_broadcaster_contrast')]:
        mean,low,high=interval(diagnostics[x])
        diagnostic_results.append(dict(contrast=name,n=21,fd_change_mean_mm=mean,fd_ci_low=low,fd_ci_high=high,
                                       spearman_rho=float(stats.spearmanr(diagnostics[x],diagnostics[y]).statistic)))
    (OUT/'motion_diagnostics.json').write_text(json.dumps({'scope':'Descriptive diagnostics; no significance claims or motion-adjusted outcome models.',
                                                       'results':diagnostic_results},indent=2))

    mapping=pd.read_csv(tracked('pipeline/atlases/roi_to_network_mapping.csv')).query('ROI>0').copy()
    assert list(mapping.ROI)==list(range(1,455))
    mask=np.load(tracked('pipeline/results/group_analysis/hcp/rest/hcp_rest_workspace_mask.npy')).astype(bool)
    minimum=freeze['minimum_coverage']['primary']
    mapping['network_short']=[NETS[int(x)] for x in mapping.Network_ID]
    mapping['frozen_hcp_workspace']=mask
    mapping['minimum_mask_coverage']=[minimum[str(i)] for i in mapping.ROI]
    mapping['retained50']=mapping.minimum_mask_coverage>=.5
    mapping['retained80']=mapping.minimum_mask_coverage>=.8
    assert mapping.retained50.sum()==347 and mapping.retained80.sum()==239
    assert int((mapping.retained50&mask).sum())==169
    mapping.to_csv(OUT/'parcel_coverage_and_workspace.csv',index=False)
    bynet=mapping.groupby('network_short').agg(n_atlas=('ROI','size'),min_coverage_p10=('minimum_mask_coverage',lambda a:a.quantile(.1)),
            min_coverage_median=('minimum_mask_coverage','median'),min_coverage_p90=('minimum_mask_coverage',lambda a:a.quantile(.9)),
            n_retained50=('retained50','sum'),n_retained80=('retained80','sum')).reindex(NETS)
    bynet.to_csv(OUT/'coverage_network_summary.csv')
    report={'date':'2026-11-30','new_inference':'One requested 16-role within-frontal maxT family using saved participant changes.',
            'other_additions':'Descriptive retained-window motion and frozen coverage summaries; existing sensitivity intervals retrieved unchanged.',
            'no_imaging_pid_or_role_recomputation':True,'no_motion_covariate':True,'all_21_retained':True,
            'focused_raw_p_reproduced':True,'source_sha256':SOURCES}
    (OUT/'receipt.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(broad.query("metric=='broadcasters_FPN'").to_string(index=False))
    print(summary.to_string(index=False))
    print(json.dumps(diagnostic_results,indent=2))
    print(sensitivity[['variant','contrast','estimate','ci_low','ci_high','p_fwer']].to_string(index=False))

if __name__=='__main__':main()
