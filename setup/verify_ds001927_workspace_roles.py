"""Independent reconstruction of released workspace counts and main inference."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import analyse_ds001927_workspace_roles as role


def main():
    folder=role.OUT
    # Round-trip decimal parsing preserves the exact binary sign-flip fractions.
    results=pd.read_csv(folder/'role_site_contrasts.csv',float_precision='round_trip')
    scans=pd.read_csv(folder/'scan_role_metrics.csv',float_precision='round_trip')
    regional=pd.read_csv(folder/'regional_roles.csv',float_precision='round_trip')
    if len(results)!=110 or len(scans)!=378:
        raise ValueError('Unexpected result inventory')
    keys=['variant','subject','site','task']
    if scans.duplicated(keys).any():
        raise ValueError('Duplicated scan identities')
    indexed=scans.set_index(keys)
    for ids,group in regional.groupby(keys):
        row=indexed.loc[ids]
        if len(group)!=row.n_workspace:
            raise ValueError('Workspace denominator mismatch')
        for network in role.publication.NETWORKS:
            for name,label in [('gateways','gateway'),('broadcasters','broadcaster'),('ties','tie')]:
                count=int(((group.network==network)&(group.role==label)).sum())
                if count!=row[name+'_'+network]:
                    raise ValueError('Regional role count mismatch')
    base=results.query("variant=='primary50_lag1' and family=='network_roles'").set_index('metric')
    people=role.queue.read(role.pid.FREEZE)['participants']['primary']
    delta=pd.read_csv(folder/'within_participant_role_changes.csv',float_precision='round_trip')
    delta=delta.query("variant=='primary50_lag1'").set_index(['subject','site'])
    metrics=role.FAMILIES['network_roles']
    x=np.array([[delta.loc[(s,'fro'),m+'_delta']-delta.loc[(s,'ctr'),m+'_delta']
                 for m in metrics] for s in people])
    praw,pcorr=role.independent_max_t(x,chunk=4096)
    np.testing.assert_array_equal(praw,base.loc[metrics].p_exact.to_numpy())
    np.testing.assert_array_equal(pcorr,base.loc[metrics].p_fwer.to_numpy())
    for name,digest in json.loads((folder/'analysis_specification.json').read_text())['input_sha256'].items():
        if role.r.sha(name)!=digest:
            raise ValueError('Source hash mismatch: '+name)
    for name,digest in json.loads((folder/'completion.json').read_text())['output_sha256'].items():
        if role.r.sha(folder/name)!=digest:
            raise ValueError('Output hash mismatch: '+name)
    receipt=dict(verified_utc=role.r.now(),all_regional_counts_reconstructed=True,network_tests=16,
        exact_patterns=2**len(people),independent_raw_and_fwer_match=True,
        output_and_source_hashes_match=True,role_scan_rows=len(scans),regional_rows=len(regional),
        result_rows=len(results),verifier_sha256=role.r.sha(Path(__file__)))
    role.r.save(folder/'independent_validation.json',receipt)
    print(json.dumps(receipt,indent=2),flush=True)


if __name__=='__main__':
    main()
