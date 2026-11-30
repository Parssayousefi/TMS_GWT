import itertools
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy import stats
import run_ds001927_pid as p


class PIDInferenceTests(unittest.TestCase):
    def test_max_t_matches_independent_exhaustive_t_tests(self):
        x=np.array([[1.,2.],[2.,-1.],[3.,4.],[-1.,3.],[.5,2.5],[4.,-2.]])
        null=[]
        for signs in itertools.product((-1,1),repeat=len(x)):
            null.append(abs(stats.ttest_1samp(np.asarray(signs)[:,None]*x,0,axis=0).statistic))
        null=np.asarray(null)
        obs=abs(stats.ttest_1samp(x,0,axis=0).statistic)
        expected=((null>=obs-1e-12).mean(0),(null.max(1)[:,None]>=obs-1e-12).mean(0))
        actual=p.exact_max_t(x,chunk=7)
        np.testing.assert_array_equal(actual,expected)
        self.assertTrue(np.all(actual[1]>=actual[0]))

    def test_zero_endpoint_and_direction_invariance(self):
        x=np.column_stack([np.zeros(8),np.arange(8)-1.5])
        raw,adjusted=p.exact_max_t(x,chunk=19)
        self.assertEqual(raw[0],1.)
        np.testing.assert_array_equal((raw,adjusted),p.exact_max_t(-x))

    def test_site_difference_is_within_person_difference_in_differences(self):
        rows=[]
        for subject,shift in [('s001',0),('s002',100)]:
            for site,pre,post in [('fro',10,14),('ctr',20,21),('occ',30,28)]:
                rows.extend([dict(subject=subject,site=site,task='restpre',lag=1,m=pre+shift),
                             dict(subject=subject,site=site,task='restpost',lag=1,m=post+shift)])
        actual=p.contrasts(pd.DataFrame(rows),['s002','s001'],[('fro','m'),('occ','m')])
        np.testing.assert_array_equal(actual,[[3,-3],[3,-3]])
        with self.assertRaises(KeyError):
            p.contrasts(pd.DataFrame(rows[:-1]),['s002'],[('occ','m')])

    def test_modes_cover_each_atom_once(self):
        self.assertEqual(sorted(a for names in p.MODES.values() for a in names),sorted(p.pg.ATOM_NAMES))

    def test_complete_analysis_handoff_with_restricted_occ_coverage(self):
        # OCC lacks a primary-only parcel. This must not invalidate the planned
        # secondary analysis or leak NaNs into either family's test inventory.
        with tempfile.TemporaryDirectory(dir=p.r.ROOT/'tmp') as tmp:
            root=Path(tmp);ws=root/'workspace.npy'
            mask=np.zeros(454,dtype=bool);mask[[0,6]]=True;np.save(ws,mask)
            subjects=['s%03d'%k for k in range(1,7)]
            freeze={'participants':{k:subjects for k in ['primary','secondary','strict']},
                'parcels_one_based':{'primary50':[1,3,7,20],'primary80':[1,3,7],
                                    'secondary50':[1,3,7],'secondary80':[1,3]}}
            records=[];rng=np.random.default_rng(4321)
            for subject,site,task in itertools.product(subjects,p.r.SITES,p.r.TASKS):
                ts=rng.normal(size=(60,454))
                if site=='occ': ts[:,19]=0.
                path=root/('%s_%s_%s_timeseries_deconv.npy'%(subject,site,task));np.save(path,ts)
                records.append(dict(subject=subject,site=site,task=task,path=str(path)))
            with patch.object(p,'OUT',root),patch.object(p,'WS_PATH',ws),patch.object(p,'matlab_check',return_value={'passed':True}):
                frame,_=p.extract(freeze,records)
                result=pd.DataFrame(p.inference(frame,freeze))
            self.assertEqual(len(frame),72)
            self.assertEqual(result.groupby('family').size().to_dict(),{
                'primary':2,'secondary_modes':12,'aachen_motivated':2,
                'strict_fd_sensitivity':2,'coverage80_sensitivity':2,'lag2_sensitivity':2})
            self.assertTrue(np.isfinite(result[['estimate','p_exact','p_fwer']].to_numpy()).all())
            self.assertEqual(len(pd.read_csv(root/'primary_leave_one_out.csv')),12)


if __name__=='__main__': unittest.main()
