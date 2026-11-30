"""Fixed ds001927 site contrasts, gated on reviewed coverage and completed signals.

Uses the existing vectorized Gaussian MMI estimator, with fresh MATLAB parity
for all 16 atoms before releasing empirical results. No other cohort is run.
"""
import argparse
import ctypes
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import time

for name in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np
import pandas as pd
from scipy import stats
from scipy.io import savemat, loadmat
import run_ds001927_downstream as r
import run_ds001927_cohort_supervisor as queue

sys.path.insert(0, str(r.ROOT / 'numit-phiid/numit'))
import phiid_gauss as pg

OUT = r.ROOT / 'output/ds001927_pid_20261128'
FREEZE = r.PROV / 'common_coverage_freeze_20261128.json'
PLAN = r.ROOT / 'docs/DS001927_SITE_COMPARISON_PLAN_20261126.md'
WS_PATH = r.ROOT / 'pipeline/results/group_analysis/hcp/rest/hcp_rest_workspace_mask.npy'
MODES = {
    'storage': ['rtr','xtx','yty','sts'],
    'transfer': ['xty','ytx'],
    'copy': ['xtr','ytr'],
    'erasure': ['rtx','rty'],
    'joint_to_individual': ['str','stx','sty'],
    'individual_to_joint': ['rts','xts','yts'],
}


def freeze_coverage():
    people = {'primary': [], 'secondary': [], 'strict': []}
    tables, hashes, exclusions = [], {}, {}
    for subject in queue.SUBJECTS:
        r.review_receipt(subject)
        path = r.qc_path(subject)
        qc = queue.read(path)
        hashes[str(path)] = r.sha(path)
        required = {(s,t) for s in ('fro','ctr') for t in r.TASKS}
        passed = {(x['session'], x['task']) for x in qc['runs'] if x['run_motion_gate_pass']}
        strict = {(x['session'], x['task']) for x in qc['runs'] if x['run_motion_gate_pass'] and x['motion']['strict_sensitivity_motion_gate_pass']}
        if required <= passed: people['primary'].append(subject)
        if len(passed) == 6: people['secondary'].append(subject)
        if required <= strict: people['strict'].append(subject)
        if not required <= passed:
            exclusions[subject] = sorted([list(k) for k in required - passed])
        path = r.ROOT / 'output/ds001927_pilot_review_20261126' / ('sub-'+subject) / 'atlas_coverage.csv'
        table = pd.read_csv(path)
        if len(table) != 6*454 or table.duplicated(['subject','session','task','roi']).any():
            raise ValueError('Incomplete/duplicate coverage table')
        if set(table.subject) != {'sub-'+subject} or set(table.roi) != set(range(1,455)):
            raise ValueError('Incorrect coverage identity/labels')
        if not np.isfinite(table.mask_coverage).all() or not table.mask_coverage.between(0,1).all():
            raise ValueError('Invalid coverage fractions')
        hashes[str(path)] = r.sha(path)
        tables.append(table)
    df = pd.concat(tables, ignore_index=True)
    parcels = {}
    minima = {}
    for design, sites in [('primary', ['fro','ctr']), ('secondary', list(r.SITES))]:
        frame = df[df.subject.isin(['sub-'+s for s in people[design]]) & df.session.isin(sites)]
        minimum = frame.groupby('roi').mask_coverage.min()
        if not (frame.groupby('roi').size() == len(people[design])*2*len(sites)).all():
            raise ValueError('Coverage intersection has missing scans')
        minima[design] = {str(int(k)): float(v) for k,v in minimum.items()}
        for threshold in (.5,.8):
            parcels[design+str(round(threshold*100))] = minimum[minimum >= threshold].index.astype(int).tolist()
    ws = np.load(WS_PATH).astype(bool)
    if ws.shape != (454,) or ws.sum() != 235:
        raise ValueError('Frozen workspace identity changed')
    counts = {k: {'regions': len(v), 'pairs': len(v)*(len(v)-1)//2,
                  'workspace_regions': int(ws[np.array(v)-1].sum()),
                  'outside_regions': int((~ws[np.array(v)-1]).sum())} for k,v in parcels.items()}
    value = dict(created_utc=r.now(), participants=people, excluded_primary=exclusions,
        parcels_one_based=parcels, counts=counts, minimum_coverage=minima,
        input_sha256=hashes, plan_sha256=r.sha(PLAN), workspace_sha256=r.sha(WS_PATH),
        method='Fixed intersections over all required scans and motion-eligible people; no PID outcomes inspected',
        analysis_release=False, signal_validation_still_required=True)
    if FREEZE.exists():
        old = queue.read(FREEZE)
        value['created_utc'] = old['created_utc']
        if old != value:
            raise RuntimeError('Frozen coverage or source evidence changed')
    else:
        with FREEZE.open('x', encoding='utf-8') as f: json.dump(value, f, indent=2)
    return value


def exact_max_t(values, chunk=32768):
    """Enumerate joint participant sign flips, with no 20-person truncation."""
    x = np.asarray(values, dtype=float)
    if x.ndim != 2 or not np.isfinite(x).all() or not 2 <= len(x) <= 23:
        raise ValueError('Invalid complete contrast matrix')
    n, m = x.shape
    sumsq = (x*x).sum(axis=0)
    def stat(sums):
        den2 = np.maximum(n*sumsq - sums*sums, 0.)
        den2 = np.where(den2 < 1e-13*np.maximum(n*sumsq, 1e-300), 0., den2)
        with np.errstate(divide='ignore', invalid='ignore'):
            t = np.abs(sums)*np.sqrt(n-1)/np.sqrt(den2)
        return np.where(sumsq == 0, 0., t)
    observed = stat(x.sum(axis=0))
    raw, adjusted = np.zeros(m, dtype=np.int64), np.zeros(m, dtype=np.int64)
    for start in range(0, 2**n, chunk):
        integers = np.arange(start, min(2**n,start+chunk), dtype=np.uint32)
        signs = 2*((integers[:,None] >> np.arange(n,dtype=np.uint32)) & 1).astype(float)-1
        null = stat(signs @ x)
        raw += (null >= observed-1e-12).sum(axis=0)
        adjusted += (null.max(axis=1)[:,None] >= observed-1e-12).sum(axis=0)
    return raw / 2**n, adjusted / 2**n


def input_file(subject, site, task):
    return r.STAGE / 'results/timeseries' / ('dataset-ds001927_sub-'+subject+'_ses-'+site+'_task-'+task+'_run-1_timeseries_deconv.npy')


def matlab_check(vectors, lags, expected, label):
    folder = OUT / label
    folder.mkdir(parents=True, exist_ok=True)
    cells = np.empty((len(vectors),1), dtype=object)
    for i,x in enumerate(vectors): cells[i,0] = x
    savemat(folder/'input.mat', {'vectors': cells, 'lags': np.asarray(lags),
        'expected': np.asarray(expected), 'atom_names': np.asarray(pg.ATOM_NAMES,dtype=object)})
    script = r.ROOT / 'setup/verify_ds001927_pid_matlab.m'
    command = [str(r.MATLAB), '-nosplash', '-nodesktop', '-singleCompThread', '-batch',
        "validation_folder='"+folder.as_posix()+"'; run('"+script.as_posix()+"');"]
    for attempt in range(1,4):
        with (folder/('matlab_attempt%d.log'%attempt)).open('w',encoding='utf-8') as stream:
            code = subprocess.run(command,cwd=r.ROOT,stdout=stream,stderr=subprocess.STDOUT,
                                  creationflags=queue.NO_WINDOW).returncode
        if code == 0:
            result = loadmat(folder/'output.mat')
            np.testing.assert_allclose(result['actual'],expected,atol=2e-8,rtol=0)
            receipt = {'cases':len(vectors), 'max_absolute_error':float(abs(result['actual']-expected).max()),
                'passed':True, 'verified_utc':r.now(), 'script_sha256':r.sha(script),
                'input_sha256':r.sha(folder/'input.mat'), 'output_sha256':r.sha(folder/'output.mat')}
            r.save(folder/'receipt.json',receipt)
            return receipt
        text = (folder/('matlab_attempt%d.log'%attempt)).read_text(errors='replace')
        if not queue.temporary_failure(text) or attempt == 3:
            raise RuntimeError('MATLAB numerical validation failed; see '+str(folder))
        for _ in range(20):
            if queue.pause_requested(): raise RuntimeError('User paused analysis')
            time.sleep(15)


def synthetic_benchmark():
    rng=np.random.default_rng(1927)
    ts = rng.normal(size=(592,347))
    for t in range(1,len(ts)): ts[t] += .65*ts[t-1]
    edges=np.array(np.triu_indices(ts.shape[1],1)).T
    t0=time.perf_counter()
    atoms=pg.phiid_atoms(pg.lagged_sigma_from_timeseries(ts,1,edges))
    elapsed=time.perf_counter()-t0
    vectors,lags,expected=[],[],[]
    for lag in (1,2):
        for k in np.linspace(0,len(edges)-1,32,dtype=int):
            pair=ts[:,edges[k]].T
            a=pg.phiid_atoms(pg.lagged_sigma_from_timeseries(pair.T,lag,np.array([[0,1]])))
            vectors.append(pair);lags.append(lag);expected.append([float(a[n][0]) for n in pg.ATOM_NAMES])
    receipt=matlab_check(vectors,lags,expected,'synthetic_benchmark')
    receipt.update(n_regions=347,n_pairs=len(edges),python_seconds=elapsed)
    r.save(OUT/'synthetic_benchmark.json',receipt)
    print(json.dumps(receipt),flush=True)


def validate_inputs(freeze):
    complete=queue.completed_batches()
    if set(complete) != set(queue.SUBJECTS):
        raise RuntimeError('Not all selected participants have completed downstream validation')
    for batch in set(complete.values()):
        entries=queue.read(queue.LOGS/batch/'manifest.json')['scans']
        r.validate_signals(entries,r.STORAGE/'downstream'/batch,deconvolved=True)
    # Union covers primary and secondary even if their eligible participants differ.
    records=[]
    for subject in sorted(set(freeze['participants']['primary']+freeze['participants']['secondary'])):
        for site,task in itertools.product(r.SITES,r.TASKS):
            if subject not in freeze['participants']['secondary'] and site=='occ': continue
            p=input_file(subject,site,task)
            ts=np.load(p)
            labels=freeze['parcels_one_based']['primary50'] if site!='occ' and subject in freeze['participants']['primary'] else freeze['parcels_one_based']['secondary50']
            ix=np.asarray(labels)-1
            if ts.ndim!=2 or ts.shape[1]!=454 or not np.isfinite(ts[:,ix]).all() or np.any(ts[:,ix].std(0,ddof=1)<1e-10):
                raise RuntimeError('Invalid signal in frozen common parcel set: '+str(p))
            records.append(dict(subject=subject,site=site,task=task,path=str(p),sha256=r.sha(p),n_timepoints=len(ts)))
    r.save(OUT/'signal_release.json',dict(released_utc=r.now(),analysis_release=True,
        coverage_sha256=r.sha(FREEZE),inputs=records,all_completed_batches=sorted(set(complete.values()))))
    return records


def extract(freeze, records):
    labels=sorted(set(freeze['parcels_one_based']['primary50']) | set(freeze['parcels_one_based']['secondary50']))
    ix=np.asarray(labels)-1
    edges=np.array(np.triu_indices(len(ix),1)).T
    pairs=ix[edges]
    ws=np.load(WS_PATH).astype(bool)
    subsets={key:np.isin(pairs[:,0],np.asarray(v)-1)&np.isin(pairs[:,1],np.asarray(v)-1) for key,v in freeze['parcels_one_based'].items()}
    outside=(~ws[pairs[:,0]])&(~ws[pairs[:,1]])&subsets['primary50']
    inside=ws[pairs[:,0]]&ws[pairs[:,1]]&subsets['primary50']
    if not outside.any() or not inside.any(): raise RuntimeError('Empty workspace subdivision')
    matrices=OUT/'atoms'; matrices.mkdir(exist_ok=True)
    np.save(OUT/'pairs_original_zero_based.npy',pairs)
    rows,vectors,lags,expected=[],[],[],[]
    for record in records:
        ts=np.load(record['path'])[:,ix]
        required_scope='secondary50' if record['site']=='occ' else 'primary50'
        active_edges=np.flatnonzero(subsets[required_scope])
        used_columns=np.unique(edges[active_edges])
        local_edges=np.searchsorted(used_columns,edges[active_edges])
        supported_ts=ts[:,used_columns]
        for lag in (1,2):
            sigma=pg.lagged_sigma_from_timeseries(supported_ts,lag,local_edges)
            supported_atoms=pg.phiid_atoms(sigma)
            if not all(np.isfinite(v).all() for v in supported_atoms.values()):
                raise RuntimeError('Nonfinite PID value: '+record['path'])
            atoms={a:np.full(len(edges),np.nan) for a in supported_atoms}
            for a,v in supported_atoms.items(): atoms[a][active_edges]=v
            modes={mode:sum(atoms[a] for a in members) for mode,members in MODES.items()}
            np.testing.assert_allclose(sum(modes.values()),atoms['tdmi'],atol=1e-10,rtol=0)
            # A direct determinant check avoids relying solely on the cofactor code.
            selected=np.linspace(0,len(active_edges)-1,16,dtype=int)
            sign,ld=np.linalg.slogdet(sigma[selected])
            if np.any(sign<=0): raise RuntimeError('Non-positive covariance')
            tdmi=.5*(np.linalg.slogdet(sigma[selected,:2,:2])[1]+np.linalg.slogdet(sigma[selected,2:,2:])[1]-ld)
            np.testing.assert_allclose(tdmi,supported_atoms['tdmi'][selected],atol=2e-8,rtol=0)
            # Fresh original two-argument MATLAB PhiIDFull, throughout the cohort.
            for k in active_edges[selected[[0,-1]]]:
                vectors.append(ts[:,edges[k]].T);lags.append(lag)
                expected.append([float(atoms[a][k]) for a in pg.ATOM_NAMES])
            prefix=Path(record['path']).name.replace('_timeseries_deconv.npy','')
            np.savez_compressed(matrices/(prefix+'_lag%d.npz'%lag), **atoms)
            row={k:record[k] for k in ('subject','site','task')};row['lag']=lag
            for scope,mask in subsets.items():
                for measure,values in {**modes,'phi_r':atoms['phi_r']}.items():
                    row[scope+'__'+measure]=float(values[mask].mean())
            row['outside_synergy_total']=float(atoms['synergy_total'][outside].mean())
            row['outside_minus_inside_synergy_total']=row['outside_synergy_total']-float(atoms['synergy_total'][inside].mean())
            rows.append(row)
        r.save(OUT/'status.json',dict(phase='extracting_pending_matlab_validation',updated_utc=r.now(),completed_scans=len(rows)//2,total_scans=len(records)))
    receipt=matlab_check(vectors,lags,expected,'empirical_matlab_parity')
    frame=pd.DataFrame(rows)
    frame.to_csv(OUT/'scan_metrics.csv',index=False)
    return frame,receipt


def contrasts(frame, people, endpoints, lag=1):
    index=frame.loc[frame.lag.eq(lag)].set_index(['subject','site','task'])
    if not index.index.is_unique: raise ValueError('Duplicate scan metric identity')
    output=[]
    for s in people:
        row=[]
        for site,metric in endpoints:
            row.append(index.loc[(s,site,'restpost'),metric]-index.loc[(s,site,'restpre'),metric]
                       -index.loc[(s,'ctr','restpost'),metric]+index.loc[(s,'ctr','restpre'),metric])
        output.append(row)
    return np.asarray(output)


def inference(frame,freeze):
    results=[]
    primary=[('fro','primary50__phi_r'),('fro','primary50__storage')]
    families=[('primary',freeze['participants']['primary'],primary,1),
        ('secondary_modes',freeze['participants']['secondary'],[(site,'secondary50__'+mode) for site in ('fro','occ') for mode in MODES],1),
        ('aachen_motivated',freeze['participants']['primary'],[('fro','outside_synergy_total'),('fro','outside_minus_inside_synergy_total')],1),
        ('strict_fd_sensitivity',freeze['participants']['strict'],primary,1),
        ('coverage80_sensitivity',freeze['participants']['primary'],[('fro','primary80__phi_r'),('fro','primary80__storage')],1),
        ('lag2_sensitivity',freeze['participants']['primary'],primary,2)]
    for name,people,endpoints,lag in families:
        x=contrasts(frame,people,endpoints,lag)
        p,pmax=exact_max_t(x)
        n=len(x)
        if n<6: raise RuntimeError('Too few participants for inferential release')
        pd.DataFrame(x,index=people,columns=[a+'__'+b for a,b in endpoints]).to_csv(OUT/(name+'_contrasts.csv'),index_label='subject')
        for j,(site,metric) in enumerate(endpoints):
            mean=float(x[:,j].mean());se=float(stats.sem(x[:,j]))
            margin=float(stats.t.ppf(.975,n-1)*se)
            row=dict(family=name,site=site,metric=metric,lag=lag,n=n,estimate=mean,
                marginal_ci_low=mean-margin,marginal_ci_high=mean+margin,
                p_exact=float(p[j]),p_fwer=float(pmax[j]),n_tests=len(endpoints))
            for s,t in itertools.product((site,'ctr'),r.TASKS):
                row[s+'_'+t+'_mean']=float(frame.loc[frame.subject.isin(people)&frame.site.eq(s)&frame.task.eq(t)&frame.lag.eq(lag),metric].mean())
            results.append(row)
    pd.DataFrame(results).to_csv(OUT/'site_contrast_results.csv',index=False)
    loo=[]
    people=freeze['participants']['primary']
    x=contrasts(frame,people,primary)
    for k,person in enumerate(people):
        reduced=np.delete(x,k,axis=0);p,pm=exact_max_t(reduced)
        for j,(_,metric) in enumerate(primary):
            loo.append(dict(omitted=person,metric=metric,estimate=float(reduced[:,j].mean()),p_fwer=float(pm[j])))
    pd.DataFrame(loo).to_csv(OUT/'primary_leave_one_out.csv',index=False)
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--freeze-only',action='store_true')
    parser.add_argument('--benchmark-only',action='store_true')
    parser.add_argument('--wait',action='store_true')
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    if args.benchmark_only:
        synthetic_benchmark();return
    freeze=freeze_coverage()
    print(json.dumps({'coverage':freeze['counts'],'n':len(freeze['participants']['primary'])}),flush=True)
    if args.freeze_only: return
    import msvcrt
    lock=(OUT/'analysis.lock').open('a+b');lock.seek(0)
    if lock.read(1)==b'': lock.write(b'0');lock.flush()
    lock.seek(0);msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    sources=[Path(__file__),Path(pg.__file__),FREEZE,PLAN,WS_PATH,r.ROOT/'setup/verify_ds001927_pid_matlab.m']
    hashes={str(p):r.sha(p) for p in sources}
    r.save(OUT/'analysis_manifest.json',dict(created_utc=r.now(),source_sha256=hashes,
        normalization='Conditional-null calibration pending; this release is raw PID and declared sensitivities',
        family_definition='Frozen dated site-comparison plan; no additional FD covariate',pid=os.getpid()))
    try:
        if not ctypes.windll.kernel32.SetThreadExecutionState(0x80000001):
            raise RuntimeError('Sleep prevention failed')
        while args.wait:
            if queue.pause_requested():
                r.save(OUT/'status.json',dict(phase='paused_by_user',updated_utc=r.now()));return
            state=queue.read(queue.RUN/'status.json')
            if state['phase']=='downstream_complete': break
            if state['phase'] in ('completed_with_held_subjects','paused_by_user'):
                raise RuntimeError('Cohort needs review before PID: '+state['phase'])
            r.save(OUT/'status.json',dict(phase='waiting_for_validated_cohort',updated_utc=r.now(),pid=os.getpid(),
                completed_subjects=state.get('completed_subjects',[]),source_sha256=hashes))
            time.sleep(20)
        for p,digest in hashes.items():
            if r.sha(p)!=digest: raise RuntimeError('Pinned analysis source changed: '+p)
        freeze_coverage()
        records=validate_inputs(freeze)
        frame,parity=extract(freeze,records)
        r.save(OUT/'status.json',dict(phase='running_fixed_family_tests',updated_utc=r.now(),matlab_parity=parity))
        results=inference(frame,freeze)
        r.save(OUT/'status.json',dict(phase='raw_pid_and_sensitivities_complete',completed_utc=r.now(),
            n_primary=len(freeze['participants']['primary']),matlab_parity=parity,
            normalization_pending=True,results_file=str(OUT/'site_contrast_results.csv')))
        print(pd.DataFrame(results).query("family == 'primary'").to_string(index=False),flush=True)
    except BaseException as exc:
        r.save(OUT/'status.json',dict(phase='failed_needs_review',updated_utc=r.now(),error=type(exc).__name__+': '+str(exc)))
        raise
    finally:
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)
        lock.close()


if __name__=='__main__': main()
