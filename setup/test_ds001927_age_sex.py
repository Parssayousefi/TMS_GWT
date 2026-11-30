"""Small independent examples protecting nuisance adjustment and family inference."""
import itertools
import unittest
import numpy as np
import analyse_ds001927_age_sex as model


class AgeSexTests(unittest.TestCase):
    def setUp(self):
        self.z = np.column_stack([[-2,-1,0,0,1,2],[-1,1,-1,1,-1,1]]).astype(float)
        self.y = np.array([[1,3],[3,-1],[-2,5],[4,2],[1,-2],[2,4]],float)

    def test_explicit_full_refits_and_all_sign_patterns(self):
        fit, p, pm = model.max_t_adjusted(self.y,self.z,[np.array([0,1])],chunk=7)
        prediction = self.y-fit['null_resid']
        null = []
        for signs in itertools.product([-1.,1.], repeat=6):
            y = prediction+np.asarray(signs)[:,None]*fit['null_resid']
            b = np.linalg.lstsq(fit['x'],y,rcond=None)[0]
            residual = y-fit['x']@b
            null.append(abs(b[0])/np.sqrt((residual**2).sum(0)/(3*6)))
        null=np.asarray(null)
        np.testing.assert_array_equal(p,(null>=fit['t']-1e-10).mean(0))
        np.testing.assert_array_equal(pm[0],(null.max(1)[:,None]>=fit['t']-1e-10).mean(0))

    def test_nuisance_signal_changes_slopes_not_adjusted_test(self):
        added=self.z@np.array([[20.,-12.],[7.,9.]])
        a=model.max_t_adjusted(self.y,self.z,[np.array([0,1])])
        b=model.max_t_adjusted(self.y+added,self.z,[np.array([0,1])])
        np.testing.assert_allclose(a[0]['beta'][0],b[0]['beta'][0],atol=1e-12)
        np.testing.assert_array_equal(a[1],b[1])
        np.testing.assert_array_equal(a[2][0],b[2][0])

    def test_no_nuisance_matches_original_paired_inference(self):
        fit,p,pm=model.max_t_adjusted(self.y,np.empty((6,0)),[np.array([0,1])])
        original=model.role.pid.exact_max_t(self.y)
        np.testing.assert_array_equal(p,original[0])
        np.testing.assert_array_equal(pm[0],original[1])
        np.testing.assert_allclose(fit['beta'][0],self.y.mean(0))

    def test_uncentered_or_rank_deficient_covariates_rejected(self):
        with self.assertRaises(ValueError): model.fit_changes(self.y,self.z+1)
        with self.assertRaises(ValueError): model.fit_changes(self.y,self.z[:,:1].repeat(2,axis=1))


if __name__=='__main__': unittest.main()
