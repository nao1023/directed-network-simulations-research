"""Analysis edge cases: censoring, nonmonotonic curves, and planned comparisons."""
import unittest
import numpy as np
from phase_plane_study import crossing, map_plan
from phase_plane_report import edges
from refine_phase_plane_gaps import select


class PhasePlaneAnalysisTest(unittest.TestCase):
    def test_crossing_is_measured_bracket_not_new_simulation_point(self):
        estimate,low,high,count=crossing([0,.2,.4],[0,.005,.025],.01)
        self.assertAlmostEqual(estimate,.25)
        self.assertEqual((low,high,count),(.2,.4,1))

    def test_no_crossing_is_undefined(self):
        estimate,low,high,count=crossing([0,.5,.99],[0,.001,.002],.01)
        self.assertTrue(np.isnan([estimate,low,high]).all())
        self.assertEqual(count,0)

    def test_first_crossing_keeps_nonmonotonicity(self):
        estimate,low,high,count=crossing([0,.1,.2,.3],[0,.02,0,.03],.01)
        self.assertEqual((low,high,count),(0,.1,2))
        self.assertAlmostEqual(estimate,.05)

    def test_uneven_p_grid_is_not_stretched_uniformly(self):
        np.testing.assert_allclose(edges([0,.05,.95,.99],0,1),[0,.025,.5,.97,1])

    def test_sir_not_duplicated_across_rate_pairs(self):
        p=map_plan(2000,30,3,[0,.5,.99],[(1,1),(2,3)],1)
        self.assertFalse(p.id.duplicated().any())
        self.assertTrue((p[p.model=='SIR'].lambdaRatio==1).all())
        self.assertTrue((p[p.model=='SIR'].muRatio==1).all())
        self.assertTrue((p[p.phi==0].policy=='NONE').all())
        self.assertFalse((p[p.phi>0].policy=='NONE').any())

    def test_gap_refinement_adds_both_diseases_without_duplicates(self):
        p=map_plan(2000,80,1,[0,.4,.8],[(1,1)],1)
        p=p[(p.graph=='ER4')&(p.phi==.3)&(p.policy=='QUARANTINE')].copy()
        p['meanRinf']=p.P*.1;p['major5']=p.P
        q=select(p,.05)
        self.assertFalse(q.id.duplicated().any())
        self.assertEqual(set(q.model),{'SIR','SPIR'})
        self.assertEqual(set(q.replica),{0,1,2})
        self.assertEqual(set(q.P),{.05,.10,.15,.20,.25,.30,.35})
        self.assertEqual(len(q),7*2*3)

    def test_censored_curves_do_not_invent_refinement_or_boundary(self):
        p=map_plan(2000,80,1,[0,.4,.8],[(1,1)],1)
        p=p[(p.graph=='ER4')&(p.phi==.3)&(p.policy=='QUARANTINE')].copy()
        p['meanRinf']=.001;p['major5']=0.
        self.assertEqual(len(select(p,.01)),0)


if __name__=='__main__':unittest.main()
