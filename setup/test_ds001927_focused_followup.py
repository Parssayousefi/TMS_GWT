import unittest
import numpy as np
import pandas as pd
import analyse_ds001927_focused_followup as f
from audit_ds001927_s011 import modified_z,ac1


class FollowupTests(unittest.TestCase):
    def test_pre_post_is_paired_even_with_large_subject_offsets(self):
        rows=[]
        for subject,offset in [('a',0),('b',1000)]:
            for site,change in [('fro',2),('ctr',5)]:
                rows.extend([dict(subject=subject,site=site,task='restpre',m=offset),
                             dict(subject=subject,site=site,task='restpost',m=offset+change)])
        frame=pd.DataFrame(rows)
        np.testing.assert_array_equal(f.changes(frame,['b','a'],'fro',['m']),[[2],[2]])
        np.testing.assert_array_equal(f.changes(frame,['b','a'],'fro',['m'])-f.changes(frame,['b','a'],'ctr',['m']),[[-3],[-3]])
        with self.assertRaises(ValueError): f.changes(pd.concat([frame,frame]),['a'],'fro',['m'])

    def test_network_denominators_are_not_interchangeable(self):
        mask=np.array([True,True,False,False]);modules=np.array([0,1,1,1])
        result=pd.DataFrame(f.network_composition(mask,modules)).set_index('network')
        self.assertEqual(result.loc['VIS','percent_network_in_workspace'],100)
        self.assertEqual(result.loc['VIS','percent_workspace_from_network'],50)
        self.assertAlmostEqual(result.loc['SMN','percent_network_in_workspace'],100/3)
        self.assertTrue(np.isnan(result.loc['DAN','percent_network_in_workspace']))

    def test_signal_and_outlier_diagnostics_have_known_behavior(self):
        x=np.arange(20.)[:,None]
        np.testing.assert_allclose(ac1(np.column_stack([x,x[::-1]])),[1,1])
        z=modified_z([-20,0,1,2,3,4,5])
        self.assertLess(z[0],-3.5)
        self.assertTrue(np.isnan(modified_z([2,2,2])).all())


if __name__=='__main__': unittest.main()
