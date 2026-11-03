"""Analytic regional targets, missing support and reference composition."""
import unittest
import numpy as np
from cpet_skeleton import SupportedTrajectory, build_reference, compare_regions, find_regions


def curve(y,mask=None):
    y=np.asarray(y,float);g=np.arange(len(y),dtype=float)
    m=np.isfinite(y) if mask is None else np.asarray(mask,bool)
    return SupportedTrajectory(g,y,m,m.copy())


class RegionalTests(unittest.TestCase):
    def test_exact_crossings_signed_mean_and_extent(self):
        for sign in [1,-1]:
            r=find_regions(np.arange(5.),sign*np.array([0.,2.,2.,2.,0.]),tolerance=1,minimum_extent=1)
            self.assertEqual(len(r),1);r=r[0]
            self.assertEqual((r['start'],r['end'],r['length']),(.5,3.5,3.))
            self.assertAlmostEqual(r['mean_difference'],sign*5.5/3)
            self.assertFalse(r['left_censored'] or r['right_censored'])

    def test_gaps_split_regions_and_censor_edges(self):
        r=find_regions(np.arange(5.),[2,2,np.nan,2,2],tolerance=1,minimum_extent=.5)
        self.assertEqual(len(r),2)
        self.assertTrue(r[0]['right_censored'] and r[1]['left_censored'])

    def test_tolerance_equality_and_short_features_are_not_regions(self):
        self.assertEqual(find_regions(np.arange(3.),[1,1,1],tolerance=1,minimum_extent=1),[])
        self.assertEqual(find_regions(np.arange(3.),[0,2,0],tolerance=1,minimum_extent=1.1),[])

    def test_reference_counts_mask_and_iqr(self):
        ref=build_reference([curve([1,2,3]),curve([3,np.nan,7]),curve([5,6,9])],minimum_contributors=3)
        np.testing.assert_array_equal(ref.contributors,[3,2,3])
        np.testing.assert_allclose(ref.values,[3,np.nan,19/3],equal_nan=True)
        np.testing.assert_allclose(ref.q25,[2,np.nan,5],equal_nan=True)
        self.assertFalse(ref.defined[1])

    def test_masked_finite_members_do_not_contribute(self):
        ref=build_reference([curve([1,999,3],[True,False,True]),curve([3,4,5])],minimum_contributors=2)
        np.testing.assert_array_equal(ref.contributors,[2,1,2])
        self.assertTrue(np.isnan(ref.values[1]))

    def test_orientation_and_joint_edge_coverage(self):
        a=curve([0,0,np.nan,0,0]);b=curve([2,2,2,2,2])
        result=compare_regions(a,b,tolerance=1,minimum_extent=.5)
        self.assertEqual(result.supported_length,2)
        self.assertEqual(result.coverage,.5)
        self.assertEqual([r['sign'] for r in result.regions],[1,1])
        self.assertTrue(np.isnan(result.difference[2]))

    def test_reference_is_first_in_comparison(self):
        ref=build_reference([curve([1,1,1]),curve([3,3,3])],minimum_contributors=2)
        r=compare_regions(ref,curve([4,4,4]),tolerance=1,minimum_extent=1)
        np.testing.assert_allclose(r.difference,2)

    def test_invalid_inputs_are_rejected(self):
        with self.assertRaises(ValueError):build_reference([],minimum_contributors=1)
        with self.assertRaises(ValueError):build_reference([curve([1,2])],minimum_contributors=2)
        with self.assertRaises(ValueError):find_regions([0,0],[1,2],tolerance=1,minimum_extent=1)
        with self.assertRaises(ValueError):find_regions([0,1],[1,2],tolerance=-1,minimum_extent=1)
        with self.assertRaises(ValueError):compare_regions(curve([0,0]),curve([0,0,0]),tolerance=1,minimum_extent=1)


if __name__=='__main__':unittest.main()
