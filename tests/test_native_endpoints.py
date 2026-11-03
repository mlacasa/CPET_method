"""Native endpoints remain available without widening the accepted domain."""
import unittest
import numpy as np
import pandas as pd
from cpet_skeleton import PhaseMarkers, transform_record


class NativeEndpointTests(unittest.TestCase):
    def recovery(self,anchor,horizon,grid):
        record=pd.DataFrame({'time_s':[0.,1.,2.,anchor,anchor+horizon/2,anchor+horizon],
            'workload_w':[0.,50.,100.,10.,10.,10.],'signal':[1.,2.,3.,10.,11.,12.]})
        return transform_record(record,PhaseMarkers(0,2,100,anchor),channels=['signal'],
            rolling_window=1,recovery_horizon_s=horizon,recovery_grid=grid).recovery['signal']

    def test_decimal_endpoints_are_invariant_to_time_origin(self):
        for anchor in [3.,10.,20.,100.,500.,1000.]:
            with self.subTest(anchor=anchor):
                c=self.recovery(anchor,.3,np.array([0.,.1,.2,.3]))
                self.assertTrue(c.defined[-1]);self.assertAlmostEqual(c.values[-1],12)

    def test_default_horizon_endpoint(self):
        c=self.recovery(76.1,180.,None)
        self.assertTrue(c.defined[-1]);self.assertAlmostEqual(c.values[-1],12)

    def test_decimal_attained_peak(self):
        w=163.89
        record=pd.DataFrame({'time_s':[0,1,2],'workload_w':[0,w/2,w],'signal':[0,50,100]})
        c=transform_record(record,PhaseMarkers(0,2,w),channels=['signal'],rolling_window=1).ramp['signal']
        self.assertTrue(c.defined[-1]);self.assertAlmostEqual(c.values[-1],100)

    def test_next_float_beyond_recovery_grid_is_excluded(self):
        end=np.nextafter(10.3,np.inf)
        record=pd.DataFrame({'time_s':[0,1,2,10.,10.1,end],
            'workload_w':[0,50,100,10,10,10],'signal':[0,1,2,10,11,999]})
        c=transform_record(record,PhaseMarkers(0,2,100,10),channels=['signal'],rolling_window=1,
            recovery_horizon_s=1,recovery_grid=np.array([0.,.1,.2,.3])).recovery['signal']
        self.assertFalse(c.defined[-1]);self.assertFalse(c.observed_bin[-1])

    def test_next_float_beyond_peak_is_excluded(self):
        w=163.89
        record=pd.DataFrame({'time_s':[0,1,2],'workload_w':[0,w/2,np.nextafter(w,np.inf)],'signal':[0,50,999]})
        c=transform_record(record,PhaseMarkers(0,2,w),channels=['signal'],rolling_window=1).ramp['signal']
        self.assertFalse(c.defined[-1])


if __name__=='__main__':unittest.main()
