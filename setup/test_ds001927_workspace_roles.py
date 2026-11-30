import unittest
import numpy as np
from scipy import stats
import analyse_ds001927_workspace_roles as role


class WorkspaceRoleTests(unittest.TestCase):
    def test_nonconsecutive_roi_mapping_and_incomplete_pairs(self):
        pairs=np.array([[0,3],[0,7],[0,9],[3,7],[3,9],[7,9]])
        values=np.array([1.,2.,3.,4.,5.,6.])
        matrix=role.region_matrix(values,pairs,np.array([0,7,9]))
        expected=np.array([[np.nan,2.,3.],[2.,np.nan,6.],[3.,6.,np.nan]])
        np.testing.assert_array_equal(matrix,expected)
        for bad_pairs,bad_values in [(pairs[:-1],values[:-1]),
                                     (np.concatenate([pairs,pairs[:1]]),np.r_[values,values[0]])]:
            with self.assertRaises(ValueError):
                role.region_matrix(bad_values,bad_pairs,np.array([0,3,7,9]))
        with self.assertRaises(ValueError):
            role.region_matrix(values,pairs,np.array([7,0,9]))
        with self.assertRaises(ValueError):
            role.region_matrix(values,pairs,np.array([0,7,7]))

    def test_missing_pairs_outside_coverage_are_not_used(self):
        pairs=np.array([[0,2],[0,8],[2,8]])
        values=np.array([1.,np.nan,np.nan])
        self.assertEqual(role.region_matrix(values,pairs,np.array([0,2]))[0,1],1.)
        with self.assertRaises(ValueError):
            role.region_matrix(values,pairs,np.array([0,2,8]))

    def test_independent_ranks_and_explicit_ties(self):
        values=np.array([3.,1.,3.,8.,1.])
        np.testing.assert_array_equal(role.independent_ranks(values),stats.rankdata(values))
        syn=np.array([.4,.3,.5,.8]);red=np.array([.3,.4,.5,.1])
        ws=np.array([True,True,True,False])
        gateway,broadcaster,score=role.publication.classify_roles(syn,red,ws)
        np.testing.assert_array_equal(gateway,[True,False,False,False])
        np.testing.assert_array_equal(broadcaster,[False,True,False,False])
        np.testing.assert_array_equal(score[:3],[1,-1,0])

    def test_pc_and_role_denominators_in_reduced_graph(self):
        rng=np.random.default_rng(7823)
        syn=rng.uniform(.1,1.,size=(9,9));syn=(syn+syn.T)/2
        red=rng.uniform(.1,1.,size=(9,9));red=(red+red.T)/2
        np.fill_diagonal(syn,np.nan);np.fill_diagonal(red,np.nan)
        modules=np.array([0,0,2,2,5,5,5,6,7])
        workspace=np.array([True,False,True,True,True,False,True,True,False])
        labels=np.arange(9)*3
        # A diagonal must not affect PC; a missing module does not create an edge.
        np.testing.assert_allclose(role.independent_pc(syn,modules),
                                   role.publication.participation_coefficient(syn,modules),rtol=0,atol=1e-14)
        row,profile=role.role_metrics(syn,red,modules,workspace,labels)
        self.assertEqual(row['n_workspace'],6)
        self.assertEqual(row['n_FPN'],2)
        self.assertEqual(row['n_SMN'],0)
        self.assertEqual(row['gateways_total']+row['broadcasters_total']+row['ties_total'],6)
        np.testing.assert_array_equal(profile.roi.to_numpy(),labels[workspace]+1)
        for net in role.publication.NETWORKS:
            self.assertEqual(sum(row[x+'_'+net] for x in ('gateways','broadcasters','ties')),row['n_'+net])
        # Identical information graphs yield rank ties, not gateways or broadcasters.
        identical,_=role.role_metrics(syn,syn,modules,workspace,labels)
        self.assertEqual(identical['ties_total'],6)
        self.assertEqual(identical['gateways_total'],0)
        self.assertEqual(identical['broadcasters_total'],0)

    def test_exact_sign_flip_agrees_with_independent_sample_sd(self):
        x=np.column_stack([np.zeros(6),[1.,2.,3.,-1.,.5,4.],[2.,-1.,4.,3.,2.5,-2.]])
        np.testing.assert_array_equal(role.independent_max_t(x,chunk=7),role.pid.exact_max_t(x,chunk=11))
        np.testing.assert_array_equal(role.independent_max_t(-x),role.independent_max_t(x))


if __name__=='__main__':
    unittest.main()
