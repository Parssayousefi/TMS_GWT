"""Audit ds001927 pairing and compute the requested publication-defined roles.

Only the new TMS cohort is calculated. HCP membership and atlas labels are read
as frozen references. This adapter does not change the preprocessing or PID.
"""
import itertools
import json
import os
from pathlib import Path
import sys
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import pandas as pd
from scipy import stats
import run_ds001927_downstream as r
import run_ds001927_pid as pid
import run_ds001927_cohort_supervisor as queue
sys.path.insert(0,str(r.ROOT/'pipeline/scripts/analysis'))
import tms_publication as publication

SOURCE=r.ROOT/'output/ds001927_pid_20261128'
OUT=r.ROOT/'output/ds001927_workspace_roles_20261129'
SPEC=r.PROV/'workspace_role_followup_plan_20261129.json'
FAMILIES={
    'total_roles':['gateways_total','broadcasters_total'],
    'network_roles':[role+'_'+net for net in publication.NETWORKS for role in ('gateways','broadcasters')],
    'literature_signature':['gateways_FPN','gateways_DAN','mean_redundancy_pc','mean_synergy_pc'],
}
METRICS=list(dict.fromkeys(m for names in FAMILIES.values() for m in names))


def independent_max_t(x,chunk=8192):
    """Audit implementation: explicitly signed observations and sample SD."""
    x=np.asarray(x,float);n=len(x)
    def statistic(values,axis):
        means=values.mean(axis=axis);sd=values.std(axis=axis,ddof=1)
        with np.errstate(divide='ignore',invalid='ignore'):
            t=abs(means)/(sd/np.sqrt(n))
        return np.where((means==0)&(sd==0),0.,t)
    observed=statistic(x,0)
    counts=np.zeros(x.shape[1],np.int64);adjusted=counts.copy()
    for start in range(0,2**n,chunk):
        codes=np.arange(start,min(start+chunk,2**n),dtype=np.uint32)
        signs=2*((codes[:,None]>>np.arange(n,dtype=np.uint32))&1).astype(float)-1
        null=statistic(signs[:,:,None]*x[None,:,:],1)
        counts+=(null>=observed-1e-12).sum(0)
        adjusted+=(null.max(1)[:,None]>=observed-1e-12).sum(0)
    return counts/2**n,adjusted/2**n


def independent_pc(matrix,modules):
    """Explicit row-wise weighted-module fractions, separate from production."""
    result=[]
    for i,row in enumerate(matrix):
        valid=np.isfinite(row)&(np.arange(len(row))!=i)
        total=row[valid].sum()
        if total==0:
            result.append(np.nan);continue
        fractions=[row[valid&(modules==module)].sum()/total for module in np.unique(modules)]
        result.append(1-np.dot(fractions,fractions))
    return np.asarray(result)


def independent_ranks(values):
    values=np.asarray(values)
    return 1+(values[:,None]>values[None,:]).sum(1)+.5*((values[:,None]==values[None,:]).sum(1)-1)


def region_matrix(values,pairs,labels):
    labels=np.asarray(labels,dtype=int)
    if labels.ndim!=1 or len(labels)<2 or not np.all(np.diff(labels)>0):
        raise ValueError('Region labels must be unique and sorted')
    pairs=np.asarray(pairs,dtype=int);values=np.asarray(values,float)
    if pairs.shape!=(len(values),2) or not np.all(pairs[:,0]<pairs[:,1]):
        raise ValueError('Expected ordered upper-triangle pairs')
    keep=np.isin(pairs[:,0],labels)&np.isin(pairs[:,1],labels)
    selected=pairs[keep]
    if len(selected)!=len(labels)*(len(labels)-1)//2 or len(np.unique(selected,axis=0))!=len(selected):
        raise ValueError('Missing or duplicate regional pairs')
    if not np.isfinite(values[keep]).all(): raise ValueError('Nonfinite covered pair')
    ij=np.searchsorted(labels,selected)
    result=np.full((len(labels),len(labels)),np.nan)
    result[ij[:,0],ij[:,1]]=values[keep]
    result[ij[:,1],ij[:,0]]=values[keep]
    return result


def role_metrics(syn,red,modules,workspace,original_labels):
    synpc=publication.participation_coefficient(syn,modules)
    redpc=publication.participation_coefficient(red,modules)
    if not np.isfinite(synpc).all() or not np.isfinite(redpc).all():
        raise ValueError('Incomplete PC in the fixed coverage graph')
    np.testing.assert_allclose(synpc,independent_pc(syn,modules),atol=2e-12,rtol=0)
    np.testing.assert_allclose(redpc,independent_pc(red,modules),atol=2e-12,rtol=0)
    gateway,broadcaster,score=publication.classify_roles(synpc,redpc,workspace)
    independent=independent_ranks(synpc[workspace])-independent_ranks(redpc[workspace])
    np.testing.assert_array_equal(score[workspace],independent)
    np.testing.assert_array_equal(gateway[workspace],independent>0)
    np.testing.assert_array_equal(broadcaster[workspace],independent<0)
    ties=workspace&~gateway&~broadcaster
    if np.any(gateway&broadcaster) or int(gateway.sum()+broadcaster.sum()+ties.sum())!=int(workspace.sum()):
        raise ValueError('Roles/ties do not partition the covered workspace')
    row=dict(gateways_total=int(gateway.sum()),broadcasters_total=int(broadcaster.sum()),
             ties_total=int(ties.sum()),n_workspace=int(workspace.sum()),
             mean_synergy_pc=float(synpc[workspace].mean()),mean_redundancy_pc=float(redpc[workspace].mean()))
    for module,network in enumerate(publication.NETWORKS):
        member=workspace&(modules==module)
        row['n_'+network]=int(member.sum())
        for name,mask in [('gateways',gateway),('broadcasters',broadcaster),('ties',ties)]:
            row[name+'_'+network]=int((member&mask).sum())
    profile=pd.DataFrame({'roi':np.asarray(original_labels)[workspace]+1,
        'network':[publication.NETWORKS[i] for i in modules[workspace]],
        'synergy_pc':synpc[workspace],'redundancy_pc':redpc[workspace],
        'rank_score':score[workspace],
        'normalized_rank_score':score[workspace]/max(int(workspace.sum())-1,1),
        'role':np.where(gateway[workspace],'gateway',np.where(broadcaster[workspace],'broadcaster','tie'))})
    return row,profile


def core_audit(freeze):
    manifest=queue.read(SOURCE/'analysis_manifest.json')
    for name,digest in manifest['source_sha256'].items():
        if r.sha(name)!=digest: raise ValueError('Frozen analysis source changed: '+name)
    completed=queue.completed_batches()
    if set(completed)!=set(queue.SUBJECTS): raise ValueError('Incomplete downstream cohort')
    batches=sorted(set(completed.values()))
    scan_total=sum(queue.read(queue.LOGS/b/'status.json')['completed_scans'] for b in batches)
    if scan_total!=136: raise ValueError('Unexpected passing scan inventory')
    release=queue.read(SOURCE/'signal_release.json')
    hashes=[x['sha256'] for x in release['inputs']]
    if len(hashes)!=126 or len(set(hashes))!=126: raise ValueError('Repeated or missing analysis inputs')
    for x in release['inputs']:
        if r.sha(x['path'])!=x['sha256']: raise ValueError('Changed signal '+x['path'])
    frame=pd.read_csv(SOURCE/'scan_metrics.csv')
    if len(frame)!=252 or frame.duplicated(['subject','site','task','lag']).any():
        raise ValueError('Repeated or missing scan metrics')
    people=freeze['participants']['primary']
    wanted={(s,c,t,k) for s,c,t,k in itertools.product(people,r.SITES,r.TASKS,(1,2))}
    if set(frame[['subject','site','task','lag']].itertuples(index=False,name=None))!=wanted:
        raise ValueError('Scan identities do not match the complete repeated design')
    indexed=frame[frame.lag.eq(1)].set_index(['subject','site','task'])
    metrics=['primary50__phi_r','primary50__storage']
    values=[];precision=[]
    for metric in metrics:
        # OCC uses a smaller coverage set and has no primary50 summary.
        primary_sites=('fro','ctr')
        before={site:np.array([indexed.loc[(s,site,'restpre'),metric] for s in people]) for site in primary_sites}
        after={site:np.array([indexed.loc[(s,site,'restpost'),metric] for s in people]) for site in primary_sites}
        change={site:after[site]-before[site] for site in primary_sites}
        contrast=change['fro']-change['ctr'];values.append(contrast)
        for site in primary_sites:
            se_paired=stats.sem(change[site]);se_unpaired=np.sqrt((before[site].var(ddof=1)+after[site].var(ddof=1))/len(people))
            precision.append(dict(metric=metric,comparison=site+'_post_minus_pre',n=len(people),estimate=change[site].mean(),
                paired_se=se_paired,hypothetical_unpaired_se=se_unpaired,se_ratio=se_paired/se_unpaired,
                pairing_correlation=np.corrcoef(before[site],after[site])[0,1]))
        se_unpaired=np.sqrt((change['fro'].var(ddof=1)+change['ctr'].var(ddof=1))/len(people))
        precision.append(dict(metric=metric,comparison='fro_change_minus_ctr_change',n=len(people),estimate=contrast.mean(),
            paired_se=stats.sem(contrast),hypothetical_unpaired_se=se_unpaired,se_ratio=stats.sem(contrast)/se_unpaired,
            pairing_correlation=np.corrcoef(change['fro'],change['ctr'])[0,1]))
    values=np.stack(values,axis=1)
    saved=pd.read_csv(SOURCE/'primary_contrasts.csv').set_index('subject').loc[people].to_numpy()
    np.testing.assert_allclose(values,saved,atol=1e-12,rtol=0)
    p,pm=independent_max_t(values)
    source_results=pd.read_csv(SOURCE/'site_contrast_results.csv').query("family=='primary'").set_index('metric').loc[metrics]
    np.testing.assert_allclose(p,source_results.p_exact,atol=1e-12,rtol=0)
    np.testing.assert_allclose(pm,source_results.p_fwer,atol=1e-12,rtol=0)
    np.testing.assert_allclose(values.mean(0),source_results.estimate,atol=1e-12,rtol=0)
    # Independent read of saved pair atoms, checking summaries before role work.
    pairs=np.load(SOURCE/'pairs_original_zero_based.npy')
    labels=np.array(freeze['parcels_one_based']['primary50'])-1
    expected_pairs=labels[np.array(np.triu_indices(len(labels),1)).T]
    np.testing.assert_array_equal(pairs,expected_pairs)
    error=0.
    for s,site,task in itertools.product(people,('fro','ctr'),r.TASKS):
        path=SOURCE/'atoms'/('dataset-ds001927_sub-'+s+'_ses-'+site+'_task-'+task+'_run-1_lag1.npz')
        with np.load(path) as a:
            storage=(a['rtr']+a['xtx']+a['yty']+a['sts']).mean()
            phir=(a['phi']+a['rtr']).mean()
        expected=indexed.loc[(s,site,task),metrics].to_numpy(float)
        error=max(error,float(abs(np.array([phir,storage])-expected).max()))
    if error>1e-12: raise ValueError('Pair-level summaries differ from scan metrics')
    pd.DataFrame(precision).to_csv(OUT/'pairing_precision.csv',index=False)
    receipt=dict(checked_utc=r.now(),participants_completed=len(completed),passing_scans=scan_total,
        primary_n=len(people),unique_analysis_signals=len(hashes),metric_rows=len(frame),
        exact_sign_patterns=2**len(people),independent_p=p.tolist(),independent_p_fwer=pm.tolist(),
        pairing_matches=True,maximum_pair_summary_error=error,source_hashes_match=True,
        original_matlab_parity=queue.read(SOURCE/'empirical_matlab_parity/receipt.json'))
    r.save(OUT/'core_audit.json',receipt)
    return receipt


def extract_roles(freeze,reference):
    pairs=np.load(SOURCE/'pairs_original_zero_based.npy')
    variants=[('primary50_lag1','primary50',1,('fro','ctr')),
              ('primary80_lag1','primary80',1,('fro','ctr')),
              ('primary50_lag2','primary50',2,('fro','ctr')),
              ('secondary50_lag1','secondary50',1,r.SITES)]
    rows,profiles,hashes=[],[],{}
    for variant,coverage,lag,sites in variants:
        labels=np.array(freeze['parcels_one_based'][coverage])-1
        modules=reference['modules'][labels];workspace=reference['workspace'][labels]
        people=freeze['participants']['secondary' if coverage.startswith('secondary') else 'primary']
        for subject,site,task in itertools.product(people,sites,r.TASKS):
            file=SOURCE/'atoms'/('dataset-ds001927_sub-'+subject+'_ses-'+site+'_task-'+task+'_run-1_lag%d.npz'%lag)
            if str(file) not in hashes: hashes[str(file)]=r.sha(file)
            with np.load(file) as a:
                syn=region_matrix(a['synergy'],pairs,labels)
                red=region_matrix(a['redundancy'],pairs,labels)
            row,profile=role_metrics(syn,red,modules,workspace,labels)
            ids=dict(variant=variant,subject=subject,site=site,task=task,lag=lag,n_regions=len(labels))
            rows.append({**ids,**row})
            for key,value in ids.items(): profile[key]=value
            profiles.append(profile)
        print('Completed role extraction:',variant,flush=True)
    frame=pd.DataFrame(rows);regional=pd.concat(profiles,ignore_index=True)
    frame.to_csv(OUT/'scan_role_metrics.csv',index=False)
    regional.to_csv(OUT/'regional_roles.csv',index=False)
    r.save(OUT/'atom_input_sha256.json',hashes)
    return frame,regional


def paired_role_changes(frame):
    changes=[]
    for (variant,subject,site),scans in frame.groupby(['variant','subject','site']):
        block=scans.set_index('task')
        if set(block.index)!=set(r.TASKS) or len(block)!=2: raise ValueError('Incomplete role pair')
        row=dict(variant=variant,subject=subject,site=site)
        for metric in METRICS+['ties_total']:
            row[metric+'_pre']=block.loc['restpre',metric]
            row[metric+'_post']=block.loc['restpost',metric]
            row[metric+'_delta']=row[metric+'_post']-row[metric+'_pre']
        if abs(row['gateways_total_delta']+row['broadcasters_total_delta']+row['ties_total_delta'])>0:
            raise ValueError('Role changes fail the fixed-denominator identity')
        changes.append(row)
    pairs=pd.DataFrame(changes)
    pairs.to_csv(OUT/'within_participant_role_changes.csv',index=False)
    return pairs


def infer_roles(frame,freeze):
    results=[];participant=[]
    for variant,scans in frame.groupby('variant'):
        people=freeze['participants']['secondary' if variant.startswith('secondary') else 'primary']
        sites=('fro','occ') if variant.startswith('secondary') else ('fro',)
        lag=int(scans.lag.iloc[0])
        for family,metrics in FAMILIES.items():
            endpoints=list(itertools.product(sites,metrics))
            x=pid.contrasts(scans,people,endpoints,lag)
            p,pm=pid.exact_max_t(x)
            for j,(site,metric) in enumerate(endpoints):
                mean=float(x[:,j].mean());se=float(stats.sem(x[:,j]));width=float(stats.t.ppf(.975,len(people)-1)*se)
                row=dict(variant=variant,family=family,site=site,metric=metric,n=len(people),n_tests=len(endpoints),
                    estimate=mean,marginal_ci_low=mean-width,marginal_ci_high=mean+width,
                    p_exact=float(p[j]),p_fwer=float(pm[j]),
                    n_positive=int((x[:,j]>0).sum()),n_negative=int((x[:,j]<0).sum()),n_zero=int((x[:,j]==0).sum()))
                for source_site,task in itertools.product((site,'ctr'),r.TASKS):
                    row[source_site+'_'+task+'_mean']=float(scans.loc[scans.site.eq(source_site)&scans.task.eq(task),metric].mean())
                row['site_mean_change']=row[site+'_restpost_mean']-row[site+'_restpre_mean']
                row['ctr_mean_change']=row['ctr_restpost_mean']-row['ctr_restpre_mean']
                if metric.startswith(('gateways','broadcasters')):
                    scope=metric.split('_',1)[1];denom='n_workspace' if scope=='total' else 'n_'+scope
                    if scans[denom].nunique()!=1: raise ValueError('Changing network denominator')
                    row['available_workspace_regions']=int(scans[denom].iloc[0])
                    row['estimate_percentage_points']=100*mean/row['available_workspace_regions'] if row['available_workspace_regions'] else np.nan
                results.append(row)
                for k,s in enumerate(people): participant.append(dict(variant=variant,family=family,site=site,metric=metric,subject=s,contrast=float(x[k,j])))
    result=pd.DataFrame(results)
    result.to_csv(OUT/'role_site_contrasts.csv',index=False)
    pd.DataFrame(participant).to_csv(OUT/'participant_role_site_contrasts.csv',index=False)
    return result


def transitions(regional):
    output=[]
    keys=['variant','subject','site','roi','network']
    table=regional.pivot(index=keys,columns='task',values='role').reset_index()
    if table[['restpre','restpost']].isna().any().any(): raise ValueError('Unpaired role classification')
    for (variant,subject,site,network),block in table.groupby(['variant','subject','site','network']):
        row=dict(variant=variant,subject=subject,site=site,network=network,n_regions=len(block))
        for a,b in itertools.product(('gateway','broadcaster','tie'),repeat=2):
            row[a+'_to_'+b]=int((block.restpre.eq(a)&block.restpost.eq(b)).sum())
        output.append(row)
    pd.DataFrame(output).to_csv(OUT/'participant_role_transitions.csv',index=False)


def figures(frame,result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    base=result.query("variant=='primary50_lag1' and family=='network_roles'")
    fig,axes=plt.subplots(1,2,figsize=(12,5.7),sharey=True)
    for ax,role,title,color in zip(axes,('gateways','broadcasters'),('Gateway change','Broadcaster change'),('#247c92','#9359a8')):
        block=base.set_index('metric').loc[[role+'_'+n for n in publication.NETWORKS]]
        y=np.arange(8)
        ax.errorbar(block.estimate,y,xerr=[block.estimate-block.marginal_ci_low,block.marginal_ci_high-block.estimate],
                    fmt='o',color=color,capsize=3)
        ax.axvline(0,color='.6',linestyle='--',linewidth=1)
        ax.set_yticks(y);ax.set_yticklabels(publication.NETWORKS)
        ax.set_title(title);ax.set_xlabel('Frontal post-pre minus control post-pre (regions)')
        ax.spines[['top','right']].set_visible(False)
    axes[0].invert_yaxis()
    fig.suptitle('Castrillon ds001927: within-participant workspace role changes',fontsize=14)
    fig.text(.5,.01,'21 participants; 169 covered HCP workspace regions. Bars: marginal 95% intervals. Network family: 16 tests.',ha='center',fontsize=9)
    fig.tight_layout(rect=[0,.05,1,.95]);fig.savefig(OUT/'workspace_role_changes.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,4.5))
    pairs=frame.query("variant=='primary50_lag1'").set_index(['subject','site','task'])
    people=sorted(frame.subject.unique())
    for ax,net in zip(axes,('FPN','DAN')):
        metric='gateways_'+net
        for s in people:
            values=[pairs.loc[(s,c,'restpost'),metric]-pairs.loc[(s,c,'restpre'),metric] for c in ('ctr','fro')]
            ax.plot([0,1],values,color='#728b95',alpha=.4,linewidth=.8,marker='o',markersize=3)
        ax.axhline(0,color='.6',linewidth=.8);ax.set_xticks([0,1]);ax.set_xticklabels(['Control site','Frontal site'])
        ax.set_title(net+' gateways');ax.set_ylabel('Post minus pre (regions)');ax.spines[['top','right']].set_visible(False)
    fig.suptitle('Each line connects the same participant across stimulation sites')
    fig.tight_layout();fig.savefig(OUT/'paired_gateway_changes.png',dpi=170);plt.close(fig)


def main():
    OUT.mkdir(parents=True,exist_ok=False)
    freeze=queue.read(pid.FREEZE);reference=publication.load_reference(r.ROOT)
    source_files=[Path(__file__),SPEC,pid.FREEZE,Path(publication.__file__),r.ROOT/'archive/notebooks_20261130/Global_Workspace_Complete_Pipeline_publication.ipynb',
        r.ROOT/'manuscript/aachen_brief_report/sources/yousefi2026.xml',*reference['input_files']]
    r.save(OUT/'analysis_specification.json',dict(started_utc=r.now(),specification=queue.read(SPEC),
        input_sha256={str(p):r.sha(p) for p in source_files}))
    audit=core_audit(freeze)
    print('Independent primary audit passed',flush=True)
    frame,regional=extract_roles(freeze,reference)
    paired_role_changes(frame);transitions(regional)
    result=infer_roles(frame,freeze);figures(frame,result)
    r.save(OUT/'completion.json',dict(completed_utc=r.now(),role_scan_rows=len(frame),regional_rows=len(regional),
        result_rows=len(result),audit=audit,normalization_pending=True,
        output_sha256={p.name:r.sha(p) for p in OUT.iterdir() if p.is_file()}))
    print(result.query("variant=='primary50_lag1'")[["family","metric","estimate","p_exact","p_fwer"]].to_string(index=False),flush=True)


if __name__=='__main__': main()
