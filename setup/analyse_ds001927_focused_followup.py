"""Bounded user-requested follow-up; original data/results are read only."""
import importlib.util
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import analyse_ds001927_workspace_roles as role
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=role.r.ROOT
OUT=ROOT/'output/ds001927_focused_followup_20261130'
SPEC=role.r.PROV/'focused_followup_20261130.json'
NETS=role.publication.NETWORKS
FOCUSED={'gateways_two':['gateways_FPN','gateways_DAN'],
         'roles_four':['gateways_FPN','broadcasters_FPN','gateways_DAN','broadcasters_DAN']}
MEASURES=['synergy_total','phi','phi_r']


def changes(frame,people,site,metrics):
    index=frame.set_index(['subject','site','task'])
    if not index.index.is_unique: raise ValueError('Duplicate scan identity')
    return np.array([[index.loc[(s,site,'restpost'),m]-index.loc[(s,site,'restpre'),m]
                      for m in metrics] for s in people],float)


def summarize(x,names,ids):
    x=np.asarray(x,float)
    if not np.isfinite(x).all(): raise ValueError('Incomplete contrast')
    p,pc=role.pid.exact_max_t(x)
    mean=x.mean(0);width=stats.t.ppf(.975,len(x)-1)*stats.sem(x,axis=0)
    return [{**ids,'metric':name,'n':len(x),'n_tests':x.shape[1],
             'estimate':mean[j],'ci_low':mean[j]-width[j],'ci_high':mean[j]+width[j],
             'p_exact':p[j],'p_fwer':pc[j],
             'n_positive':int((x[:,j]>0).sum()),'n_negative':int((x[:,j]<0).sum())}
            for j,name in enumerate(names)]


def role_tests(freeze):
    scans=pd.read_csv(role.OUT/'scan_role_metrics.csv',float_precision='round_trip')
    rows=[];individual=[]
    for variant,block in scans.groupby('variant'):
        people=freeze['participants']['secondary' if variant.startswith('secondary') else 'primary']
        for family,metrics in FOCUSED.items():
            ctr=changes(block,people,'ctr',metrics)
            if variant.startswith('secondary'):
                endpoints=[(site,m) for site in ('fro','occ') for m in metrics]
                x=np.column_stack([changes(block,people,s,metrics)-ctr for s in ('fro','occ')])
                ids=dict(variant=variant,contrast='joint_active_site_minus_ctr',family=family)
                rows+=summarize(x,[s+'__'+m for s,m in endpoints],ids)
            else:
                fro=changes(block,people,'fro',metrics)
                for contrast,x in [('fro_minus_ctr',fro-ctr),('fro_post_minus_pre',fro)]:
                    ids=dict(variant=variant,contrast=contrast,family=family)
                    rows+=summarize(x,metrics,ids)
                    for k,s in enumerate(people):
                        for j,m in enumerate(metrics):
                            individual.append({**ids,'subject':s,'metric':m,'change':x[k,j]})
    result=pd.DataFrame(rows);result.to_csv(OUT/'focused_role_tests.csv',index=False)
    pd.DataFrame(individual).to_csv(OUT/'focused_participant_contrasts.csv',index=False)
    return result


def workspace_from_strength(syn,red):
    # Invoke the frozen definition only on the new TMS strengths.
    result=GWT.identify_workspace(np.asarray(syn),np.asarray(red))
    independent=pd.Series(syn).rank().to_numpy()-pd.Series(red).rank().to_numpy()
    np.testing.assert_array_equal(result[1],independent)
    return result[0],result[1]


def network_composition(mask,modules):
    rows=[]
    for i,net in enumerate(NETS):
        n=int((modules==i).sum());w=int((mask&(modules==i)).sum())
        rows.append(dict(network=net,network_regions=n,workspace_regions=w,
            percent_network_in_workspace=100*w/n if n else np.nan,
            percent_workspace_from_network=100*w/int(mask.sum()) if mask.any() else np.nan))
    return rows


def extract_and_workspace(freeze,reference):
    pairs=np.load(role.SOURCE/'pairs_original_zero_based.npy')
    rows=[];strengths={};input_hashes={}
    for variant,coverage,lag,sites in [('primary50_lag1','primary50',1,('fro','ctr')),
             ('primary80_lag1','primary80',1,('fro','ctr')),
             ('primary50_lag2','primary50',2,('fro','ctr')),
             ('secondary50_lag1','secondary50',1,('fro','ctr','occ'))]:
        labels=np.array(freeze['parcels_one_based'][coverage])-1
        people=freeze['participants']['secondary' if variant.startswith('secondary') else 'primary']
        valid=np.isin(pairs[:,0],labels)&np.isin(pairs[:,1],labels)
        ws=reference['workspace']
        outside=valid&~ws[pairs[:,0]]&~ws[pairs[:,1]]
        inside=valid&ws[pairs[:,0]]&ws[pairs[:,1]]
        for s,site,task in itertools.product(people,sites,role.r.TASKS):
            file=role.SOURCE/'atoms'/f'dataset-ds001927_sub-{s}_ses-{site}_task-{task}_run-1_lag{lag}.npz'
            if str(file) not in input_hashes: input_hashes[str(file)]=role.r.sha(file)
            with np.load(file) as atom:
                row=dict(variant=variant,subject=s,site=site,task=task,
                         outside_pairs=int(outside.sum()),inside_pairs=int(inside.sum()))
                for measure in MEASURES:
                    if not np.isfinite(atom[measure][valid]).all(): raise ValueError('Nonfinite covered pair')
                    row['outside_'+measure]=atom[measure][outside].mean()
                    row['inside_'+measure]=atom[measure][inside].mean()
                    row['outside_minus_inside_'+measure]=row['outside_'+measure]-row['inside_'+measure]
                rows.append(row)
                if variant in ('primary50_lag1','primary80_lag1'):
                    strengths[(variant,s,site,task)]=np.stack([
                        np.nansum(role.region_matrix(atom[m],pairs,labels),axis=1)
                        for m in ('synergy','redundancy')])
        print('Completed information extraction',variant,flush=True)
    scans=pd.DataFrame(rows);scans.to_csv(OUT/'outside_information_scan_metrics.csv',index=False)
    role.r.save(OUT/'atom_input_hashes.json',input_hashes)
    rows=[]
    for variant,block in scans.groupby('variant'):
        metrics=['outside_'+m for m in MEASURES]
        people=freeze['participants']['secondary' if variant.startswith('secondary') else 'primary']
        ctr=changes(block,people,'ctr',metrics)
        if variant.startswith('secondary'):
            x=np.column_stack([changes(block,people,s,metrics)-ctr for s in ('fro','occ')])
            names=[s+'__'+m for s in ('fro','occ') for m in metrics]
            rows+=summarize(x,names,dict(variant=variant,contrast='joint_active_site_minus_ctr'))
        else:
            fro=changes(block,people,'fro',metrics)
            for contrast,x in [('fro_minus_ctr',fro-ctr),('fro_post_minus_pre',fro)]:
                rows+=summarize(x,metrics,dict(variant=variant,contrast=contrast))
    tests=pd.DataFrame(rows);tests.to_csv(OUT/'outside_information_tests.csv',index=False)
    # Preserve the original candidate's full-sample mean as an independent check.
    old=pd.read_csv(role.SOURCE/'site_contrast_results.csv').query("family=='aachen_motivated' and metric=='outside_synergy_total'").iloc[0]
    new=tests.query("variant=='primary50_lag1' and contrast=='fro_minus_ctr' and metric=='outside_synergy_total'").iloc[0]
    np.testing.assert_allclose([new.estimate,new.p_exact],[old.estimate,old.p_exact],rtol=0,atol=1e-12)
    compositions=[];regions=[];summaries=[];bootrows=[]
    for coverage in ('primary50','primary80'):
        variant=coverage+'_lag1';labels=np.array(freeze['parcels_one_based'][coverage])-1
        modules=reference['modules'][labels];hcp=reference['workspace'][labels]
        people=freeze['participants']['primary']
        conditions={site+'_'+task:np.stack([strengths[(variant,s,site,task)] for s in people])
                     for site,task in itertools.product(('fro','ctr'),role.r.TASKS)}
        conditions['baseline_mean']=(conditions['fro_restpre']+conditions['ctr_restpre'])/2
        for condition,values in conditions.items():
            mean=values.mean(0);mask,gradient=workspace_from_strength(*mean)
            for row in network_composition(mask,modules):
                compositions.append(dict(coverage=coverage,condition=condition,**row))
            for k,roi in enumerate(labels):
                regions.append(dict(coverage=coverage,condition=condition,roi=roi+1,network=NETS[modules[k]],
                    tms_workspace=bool(mask[k]),hcp_workspace=bool(hcp[k]),gradient=float(gradient[k])))
            shared=int((mask&hcp).sum());dice=2*shared/(mask.sum()+hcp.sum())
            summaries.append(dict(coverage=coverage,condition=condition,n=len(people),n_parcels=len(labels),
                workspace_regions=int(mask.sum()),hcp_workspace_regions=int(hcp.sum()),shared=shared,dice=float(dice)))
        for row in network_composition(hcp,modules):
            compositions.append(dict(coverage=coverage,condition='frozen_hcp_same_coverage',**row))
        rng=np.random.default_rng(20261130)
        values=conditions['baseline_mean']
        for draw in range(2000):
            mask,_=workspace_from_strength(*values[rng.integers(len(people),size=len(people))].mean(0))
            for row in network_composition(mask,modules):
                bootrows.append(dict(coverage=coverage,draw=draw,**row))
    for row in network_composition(reference['workspace'],reference['modules']):
        compositions.append(dict(coverage='full454',condition='frozen_hcp_yousefi',**row))
    composition=pd.DataFrame(compositions);composition.to_csv(OUT/'workspace_network_composition.csv',index=False)
    pd.DataFrame(regions).to_csv(OUT/'derived_workspace_regions.csv',index=False)
    pd.DataFrame(summaries).to_csv(OUT/'derived_workspace_summary.csv',index=False)
    boot=pd.DataFrame(bootrows);boot.to_csv(OUT/'workspace_participant_bootstraps.csv',index=False)
    ci=boot.groupby(['coverage','network']).percent_network_in_workspace.quantile([.025,.975]).unstack()
    ci.columns=['bootstrap_ci_low','bootstrap_ci_high'];ci.to_csv(OUT/'workspace_network_bootstrap_intervals.csv')
    return composition,tests


def plots(composition,tests,roles):
    fig,axes=plt.subplots(1,2,figsize=(13,5),layout='constrained')
    for ax,field,title in zip(axes,['percent_network_in_workspace','percent_workspace_from_network'],
                             ['How much of each network is in the workspace?','Which networks make up the workspace?']):
        for j,(condition,coverage,label,color) in enumerate([
            ('frozen_hcp_yousefi','full454','Yousefi HCP reference (454 parcels)','#aaaaaa'),
            ('frozen_hcp_same_coverage','primary50','HCP reference restricted to our coverage','#3c8d9e'),
            ('baseline_mean','primary50','TMS-derived pretreatment workspace','#bd773c')]):
            block=composition.query('condition==@condition and coverage==@coverage').set_index('network').loc[list(NETS)]
            ax.bar(np.arange(8)+(j-1)*.26,block[field],width=.25,label=label,color=color)
        ax.set_xticks(np.arange(8));ax.set_xticklabels(NETS);ax.set_ylabel('Percent');ax.set_title(title,fontsize=11)
        ax.spines[['top','right']].set_visible(False)
    axes[0].legend(fontsize=8,loc='upper left');axes[0].set_ylim(0,125)
    fig.savefig(OUT/'workspace_network_composition.png',dpi=170);plt.close(fig)
    selected=roles.query("variant=='primary50_lag1' and family=='roles_four'")
    fig,axes=plt.subplots(1,2,figsize=(12,4.5),layout='constrained',sharey=True)
    for ax,contrast,title in zip(axes,['fro_post_minus_pre','fro_minus_ctr'],['Frontal session: post minus pre','Frontal change minus control change']):
        block=selected.query('contrast==@contrast').set_index('metric').loc[FOCUSED['roles_four']]
        ax.errorbar(block.estimate,np.arange(4),xerr=[block.estimate-block.ci_low,block.ci_high-block.estimate],fmt='o',capsize=4,color='#2a7186')
        ax.axvline(0,color='.6',linestyle='--');ax.set_yticks(np.arange(4));ax.set_yticklabels(['FPN gateways','FPN broadcasters','DAN gateways','DAN broadcasters'])
        ax.set_title(title,fontsize=11);ax.set_xlabel('Mean change (regions)');ax.spines[['top','right']].set_visible(False)
    axes[0].invert_yaxis();fig.suptitle('Same 21 participants; marginal 95% intervals; focused family of four')
    fig.savefig(OUT/'focused_role_comparisons.png',dpi=170);plt.close(fig)


def main():
    OUT.mkdir(parents=True,exist_ok=False)
    freeze=role.queue.read(role.pid.FREEZE);reference=role.publication.load_reference(ROOT)
    global GWT
    path=ROOT/'pipeline/scripts/analysis/05_group_average_workspace.py'
    spec=importlib.util.spec_from_file_location('frozen_workspace',path);GWT=importlib.util.module_from_spec(spec);spec.loader.exec_module(GWT)
    files=[Path(__file__),SPEC,role.pid.FREEZE,path,role.OUT/'scan_role_metrics.csv',*reference['input_files']]
    role.r.save(OUT/'manifest.json',dict(started_utc=role.r.now(),specification=role.queue.read(SPEC),source_sha256={str(p):role.r.sha(p) for p in files}))
    roles=role_tests(freeze)
    composition,info=extract_and_workspace(freeze,reference)
    plots(composition,info,roles)
    role.r.save(OUT/'completion.json',dict(completed_utc=role.r.now(),role_result_rows=len(roles),information_result_rows=len(info),
        output_sha256={p.name:role.r.sha(p) for p in OUT.iterdir() if p.is_file()}))
    print(roles.query("variant=='primary50_lag1'")[["contrast","family","metric","estimate","p_exact","p_fwer"]].to_string(index=False),flush=True)
    print(info.query("variant=='primary50_lag1'").to_string(index=False),flush=True)


if __name__=='__main__': main()
