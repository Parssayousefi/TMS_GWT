"""Descriptive/inference sensitivity after inspecting the paired role plot.

Every participant is omitted in turn. No participant exclusion is made and
no omission result replaces the full-sample analysis.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import analyse_ds001927_workspace_roles as role


def main():
    source=role.OUT/'within_participant_role_changes.csv'
    people=role.queue.read(role.pid.FREEZE)['participants']['primary']
    metrics=role.FAMILIES['network_roles']
    out=role.OUT/'influence_diagnostic'
    out.mkdir(exist_ok=False)
    role.r.save(out/'specification.json',dict(started_utc=role.r.now(),
        motivation='Large control-session FPN shift visible in the completed paired plot; check every participant omission',
        analysis='All 21 leave-one-out fits of the unchanged 16-network-role family at primary coverage/lag',
        interpretation='Sensitivity only; no exclusions or replacement of the main full-sample result',
        source_sha256=role.r.sha(source),script_sha256=role.r.sha(Path(__file__))))
    frame=pd.read_csv(source,float_precision='round_trip')
    frame=frame.query("variant=='primary50_lag1'").set_index(['subject','site'])
    x=np.array([[frame.loc[(s,'fro'),m+'_delta']-frame.loc[(s,'ctr'),m+'_delta']
                 for m in metrics] for s in people])
    rows=[]
    for k,person in enumerate(people):
        subset=np.delete(x,k,axis=0)
        p,pm=role.pid.exact_max_t(subset)
        for j,metric in enumerate(metrics):
            rows.append(dict(omitted_subject=person,n=len(subset),metric=metric,
                estimate=float(subset[:,j].mean()),p_exact=float(p[j]),p_fwer=float(pm[j]),n_tests=len(metrics)))
    result=pd.DataFrame(rows)
    result.to_csv(out/'all_network_leave_one_out.csv',index=False)
    contrasts=pd.DataFrame(x,index=people,columns=metrics)
    contrasts.index.name='subject'
    contrasts.to_csv(out/'full_sample_participant_contrasts.csv')
    summary=result.groupby('metric').agg(min_estimate=('estimate','min'),max_estimate=('estimate','max'),
        min_raw_p=('p_exact','min'),min_fwer_p=('p_fwer','min'),max_fwer_p=('p_fwer','max'))
    summary['full_sample_median']=contrasts.median()
    summary.to_csv(out/'leave_one_out_summary.csv')
    role.r.save(out/'completion.json',dict(completed_utc=role.r.now(),rows=len(result),omissions=len(people),
        output_sha256={p.name:role.r.sha(p) for p in out.iterdir() if p.is_file()}))
    print(summary.loc[[m for m in metrics if m.endswith(('FPN','DAN'))]].to_string(),flush=True)
    print(contrasts.sort_values('gateways_FPN')[['gateways_FPN','broadcasters_FPN']].to_string(),flush=True)


if __name__=='__main__':
    main()
