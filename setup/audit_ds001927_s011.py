"""Diagnostic review of an influential participant, without changing exclusions."""
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd
import nibabel as nib
import analyse_ds001927_workspace_roles as role
import analyse_ds001927_focused_followup as follow
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=follow.OUT/'s011_diagnostics'
CONDITIONS=[('fro','restpre'),('fro','restpost'),('ctr','restpre'),('ctr','restpost')]
COLORS=['#b0b6ba','#b0b6ba','#b0b6ba','#b0b6ba']


def modified_z(values):
    values=np.asarray(values,float);median=np.median(values);mad=np.median(abs(values-median))
    return .67448975*(values-median)/mad if mad>0 else np.full(len(values),np.nan)


def ac1(ts):
    a=ts[:-1]-ts[:-1].mean(0);b=ts[1:]-ts[1:].mean(0)
    return (a*b).sum(0)/np.sqrt((a*a).sum(0)*(b*b).sum(0))


def main():
    OUT.mkdir(parents=True,exist_ok=False)
    freeze=role.queue.read(role.pid.FREEZE);people=freeze['participants']['primary']
    ref=role.publication.load_reference(role.r.ROOT)
    labels=np.asarray(freeze['parcels_one_based']['primary50'])-1
    fpn=labels[(ref['modules'][labels]==5)&ref['workspace'][labels]]
    sources={};rows=[];signals={};confounds={};maxerror=0.
    edges=np.array(np.triu_indices(len(labels),1)).T
    for subject in people:
        qcfile=role.r.qc_path(subject);sources[str(qcfile)]=role.r.sha(qcfile)
        qc=json.loads(qcfile.read_text())
        covfile=role.r.ROOT/'output/ds001927_pilot_review_20261126'/('sub-'+subject)/'atlas_coverage.csv'
        sources[str(covfile)]=role.r.sha(covfile);coverage=pd.read_csv(covfile)
        for site,task in CONDITIONS:
            run=next(v for v in qc['runs'] if v['session']==site and v['task']==task)
            stem=f'dataset-ds001927_sub-{subject}_ses-{site}_task-{task}_run-1'
            tsdir=role.r.STAGE/'results/timeseries'
            paths=[tsdir/(stem+'_timeseries.npy'),tsdir/(stem+'_timeseries_deconv.npy')]
            clean,dec=[np.load(p) for p in paths]
            for p in paths: sources[str(p)]=role.r.sha(p)
            assert clean.shape==dec.shape==(592,454)
            assert np.isfinite(clean[:,labels]).all() and np.isfinite(dec[:,labels]).all()
            subset=coverage.query('session==@site and task==@task').set_index('roi').loc[fpn+1]
            assert len(subset)==35 and subset.mask_coverage.ge(.5-1e-12).all()
            m=run['motion']
            row=dict(subject=subject,site=site,task=task,condition=site+'_'+task,
                mean_fd=m['mean_fd_mm'],dvars_flag_fraction=m['std_dvars_above_threshold_count_retained']/592,
                mean_std_dvars=m['mean_std_dvars_retained'],fpn_mask_coverage=subset.mask_coverage.mean(),
                fpn_clean_sd_ratio=np.median(clean[:,fpn].std(0))/np.median(clean[:,labels].std(0)),
                fpn_deconv_sd_ratio=np.median(dec[:,fpn].std(0))/np.median(dec[:,labels].std(0)),
                fpn_deconv_ac1=np.median(ac1(dec[:,fpn])),all_gates_pass=bool(run['run_motion_gate_pass']))
            rows.append(row)
            if subject=='s011':
                signals[(site,task)]=(clean[:,labels],dec[:,labels])
                folder=role.r.DERIV/'sub-s011'/('ses-'+site)/'func'
                cfile=folder/f'sub-s011_ses-{site}_task-{task}_desc-confounds_timeseries.tsv'
                sources[str(cfile)]=role.r.sha(cfile)
                assert role.r.sha(cfile)==run['confounds_sha256']
                confounds[(site,task)]=pd.read_csv(cfile,sep='\t').iloc[8:].reset_index(drop=True)
                sigma=role.pid.pg.lagged_sigma_from_timeseries(dec[:,labels],1,edges)
                regenerated=role.pid.pg.phiid_atoms(sigma)
                saved=role.SOURCE/'atoms'/(stem+'_lag1.npz')
                sources[str(saved)]=role.r.sha(saved)
                with np.load(saved) as atom:
                    for name in regenerated:
                        err=float(np.max(abs(regenerated[name]-atom[name])))
                        maxerror=max(maxerror,err)
                        np.testing.assert_allclose(regenerated[name],atom[name],rtol=0,atol=1e-11)
    quality=pd.DataFrame(rows);quality.to_csv(OUT/'all_participant_scan_quality.csv',index=False)
    focal=quality.query("subject=='s011'").copy()
    measures=['mean_fd','dvars_flag_fraction','fpn_mask_coverage','fpn_clean_sd_ratio','fpn_deconv_sd_ratio','fpn_deconv_ac1']
    ranks=[]
    for row in focal.itertuples():
        for metric in measures:
            values=quality.query('condition==@row.condition')[metric].to_numpy()
            value=getattr(row,metric)
            ranks.append(dict(condition=row.condition,metric=metric,value=value,minimum=values.min(),
                maximum=values.max(),median=np.median(values),rank_low_to_high=1+int((values<value).sum()),n=21,
                modified_z=float(modified_z(values)[np.flatnonzero(quality.query('condition==@row.condition').subject.eq('s011').to_numpy())[0]])))
    pd.DataFrame(ranks).to_csv(OUT/'s011_matched_scan_quality_ranks.csv',index=False)
    scans=pd.read_csv(role.OUT/'scan_role_metrics.csv').query("variant=='primary50_lag1'")
    idx=scans.set_index(['subject','site','task'])
    contrasts={m:follow.changes(scans,people,'fro',[m]).ravel()-follow.changes(scans,people,'ctr',[m]).ravel()
               for m in ('gateways_FPN','broadcasters_FPN')}
    influence=[]
    for metric,values in contrasts.items():
        q1,q3=np.quantile(values,[.25,.75]);iqr=q3-q1
        for s,v,z in zip(people,values,modified_z(values)):
            influence.append(dict(subject=s,metric=metric,contrast=v,modified_z=z,
                tukey_low=q1-1.5*iqr,tukey_high=q3+1.5*iqr,outside_tukey_fence=bool(v<q1-1.5*iqr or v>q3+1.5*iqr)))
    pd.DataFrame(influence).to_csv(OUT/'outcome_outlier_descriptors.csv',index=False)
    fig,axes=plt.subplots(2,2,figsize=(11,9),layout='constrained')
    for ax,site in zip(axes[0],('fro','ctr')):
        x=np.array([idx.loc[(s,site,'restpre'),'gateways_FPN'] for s in people]);y=np.array([idx.loc[(s,site,'restpost'),'gateways_FPN'] for s in people])
        ax.scatter(x,y,color='#6793a1',alpha=.6);k=people.index('s011');ax.scatter(x[k],y[k],color='#c74336',s=85,zorder=3)
        ax.annotate('s011',(x[k],y[k]),xytext=(5,5),textcoords='offset points',color='#a32f26')
        limit=max(x.max(),y.max())+2;ax.plot([0,limit],[0,limit],color='.6',linestyle='--')
        ax.set(xlabel='Pre: FPN gateways',ylabel='Post: FPN gateways',title=site.upper()+' session')
    for ax,(metric,values) in zip(axes[1],contrasts.items()):
        order=np.argsort(values);colors=['#c74336' if people[k]=='s011' else '#6793a1' for k in order]
        ax.scatter(values[order],np.arange(21),color=colors);ax.axvline(0,color='.6',linestyle='--')
        ax.set_yticks(np.arange(21));ax.set_yticklabels([people[k] for k in order],fontsize=8)
        ax.set(title=metric.replace('_',' '),xlabel='Frontal change minus control change (regions)')
    fig.suptitle('s011 is influential in FPN role changes; all 21 participants retained')
    fig.savefig(OUT/'participant_outcome_plots.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(2,3,figsize=(13,7),layout='constrained')
    names=['Mean FD (mm)','Fraction standardized DVARS >1.5','FPN mask coverage','FPN / overall clean signal SD','FPN / overall deconvolved SD','FPN deconvolved lag-1 autocorrelation']
    rng=np.random.default_rng(17)
    for ax,metric,name in zip(axes.flat,measures,names):
        for k,(site,task) in enumerate(CONDITIONS):
            block=quality.query('site==@site and task==@task')
            ax.scatter(k+rng.uniform(-.13,.13,len(block)),block[metric],s=14,color='#7f9fa9',alpha=.65)
            row=block.query("subject=='s011'").iloc[0]
            ax.scatter(k,row[metric],s=85,color='#c74336',marker='*',zorder=3)
        ax.set_xticks(range(4));ax.set_xticklabels(['FRO pre','FRO post','CTR pre','CTR post'],rotation=25,fontsize=8);ax.set_title(name,fontsize=10)
    fig.suptitle('Matched-condition QC comparisons: s011 in red, all other participants in blue')
    fig.savefig(OUT/'participant_quality_comparison.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(4,2,figsize=(13,9),layout='constrained')
    for row,condition in enumerate(CONDITIONS):
        data=confounds[condition];t=np.arange(len(data))*1.25
        for ax,metric,limit in [(axes[row,0],'framewise_displacement',.5),(axes[row,1],'std_dvars',1.5)]:
            ax.plot(t,data[metric],linewidth=.7,color='#2c7b91');ax.axhline(limit,color='#bb463b',linestyle='--',linewidth=.8)
            ax.set_title('s011 '+ ' '.join(condition)+' | '+metric,fontsize=10);ax.set_xlabel('Seconds in retained record')
    fig.suptitle('Confounds before denoising: dashed lines are diagnostic thresholds')
    fig.savefig(OUT/'subject_motion_dvars.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(4,2,figsize=(13,10),layout='constrained')
    order=np.argsort(ref['modules'][labels],kind='stable')
    for row,condition in enumerate(CONDITIONS):
        for col,stage in enumerate(('CONN denoised','Deconvolved')):
            data=signals[condition][col];z=(data-data.mean(0))/data.std(0)
            axes[row,col].imshow(z[:,order].T,aspect='auto',vmin=-2.5,vmax=2.5,cmap='RdBu_r',extent=[0,740,347,0])
            axes[row,col].set_title('s011 '+' '.join(condition)+' | '+stage,fontsize=10)
            axes[row,col].set_xlabel('Seconds in retained record');axes[row,col].set_ylabel('347 parcels, network order')
    fig.suptitle('Signal carpets: each parcel standardized separately for display')
    fig.savefig(OUT/'subject_signal_carpets.png',dpi=160);plt.close(fig)
    regions=pd.read_csv(role.OUT/'regional_roles.csv').query("variant=='primary50_lag1' and subject=='s011' and network=='FPN'")
    fig,axes=plt.subplots(1,2,figsize=(11,5),layout='constrained')
    for ax,site in zip(axes,('fro','ctr')):
        block=regions.query('site==@site').pivot(index='roi',columns='task',values='rank_score')
        ax.scatter(block.restpre,block.restpost,color='#2e7b8b')
        ax.axhline(0,color='.4');ax.axvline(0,color='.4');ax.plot([-169,169],[-169,169],color='.6',linestyle='--')
        ax.set(xlabel='Pre: synergy-PC rank minus redundancy-PC rank',ylabel='Post: same rank difference',title=site.upper()+' | FPN role thresholds')
        block.to_csv(OUT/(site+'_fpn_rank_scores.csv'))
    fig.savefig(OUT/'subject_fpn_rank_shift.png',dpi=170);plt.close(fig)
    spatial_plot(labels,fpn,sources)
    role.r.save(OUT/'completion.json',dict(completed_utc=role.r.now(),subject='s011',sample_n=21,
        cached_pid_regeneration_max_error=maxerror,regenerated_scans=4,regenerated_pairs_per_scan=len(edges),
        source_sha256=sources,script_sha256=role.r.sha(Path(__file__)),exclusion_applied=False,
        output_sha256={p.name:role.r.sha(p) for p in OUT.iterdir() if p.is_file()}))
    print('s011 PID regeneration maximum error:',maxerror,flush=True)
    print(pd.DataFrame(influence).query("subject=='s011'").to_string(index=False),flush=True)
    print(pd.DataFrame(ranks).to_string(index=False),flush=True)


def spatial_plot(labels,fpn,sources):
    atlaspath=role.r.ROOT/'pipeline/atlases/schaefer_400_tian_54_combined.nii.gz'
    atlas=nib.load(atlaspath);a=np.asarray(atlas.dataobj);sources[str(atlaspath)]=role.r.sha(atlaspath)
    anatpath=role.r.DERIV/'sub-s011/anat/sub-s011_space-MNI152NLin2009cAsym_res-2_desc-brain_mask.nii.gz'
    anat=nib.load(anatpath);np.testing.assert_allclose(anat.affine,atlas.affine,atol=1e-5)
    brain=np.asarray(anat.dataobj);sources[str(anatpath)]=role.r.sha(anatpath)
    selected=np.isin(a,fpn+1);inverse=np.linalg.inv(atlas.affine)
    fig,axes=plt.subplots(4,5,figsize=(14,11),layout='constrained')
    for row,(site,task) in enumerate(CONDITIONS):
        path=role.r.DERIV/f'sub-s011/ses-{site}/func/sub-s011_ses-{site}_task-{task}_space-MNI152NLin2009cAsym_res-2_boldref.nii.gz'
        im=nib.load(path);np.testing.assert_allclose(im.affine,atlas.affine,atol=1e-5)
        values=im.get_fdata(dtype=np.float32);sources[str(path)]=role.r.sha(path)
        maximum=np.percentile(values[values>0],98)
        for ax,z in zip(axes[row],[-10,0,20,40,60]):
            k=int(round((inverse@np.array([0,0,z,1]))[2]))
            ax.imshow(values[:,:,k].T,origin='lower',cmap='gray',vmin=0,vmax=maximum)
            for volume,color in [(brain,'#4cae7e'),(selected,'#e8b44f')]:
                plane=volume[:,:,k].T
                if plane.min()<.5<plane.max(): ax.contour(plane,levels=[.5],colors=[color],linewidths=.55)
            ax.set_title(f'{site.upper()} {task[4:]} | z={z}',fontsize=10);ax.axis('off')
    fig.suptitle('s011 BOLD references before CONN: anatomy boundary (green), eligible workspace FPN parcels (gold)')
    fig.savefig(OUT/'subject_spatial_coverage.png',dpi=160);plt.close(fig)


if __name__=='__main__': main()
