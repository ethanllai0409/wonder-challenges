"""Scientific controls for independent geometry and model sensitivity."""
import sys,math,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from satellite_model import SPLINE,ECEF,FU,C,components,velocity
from six_burst import solve
from continuous_six_certificate import certify


class Controls(unittest.TestCase):
    def test_cartesian_range_derivative_independent_doppler(self):
        rng=np.random.default_rng(370)
        for _ in range(100):
            t=rng.uniform(66330,87000);x=rng.uniform(80,100);y=rng.uniform(-40,8)
            h=rng.uniform(0,12000);a=rng.uniform(0,360);v=rng.uniform(100,300);up=rng.uniform(-100,30)
            s=SPLINE(t);sv=SPLINE(t,1);p=np.array(ECEF.transform(x,y,h));av=velocity(x,y,a,v,up)
            dt=.002
            change=(np.linalg.norm(s+sv*dt-p-av*dt)-np.linalg.norm(s-sv*dt-p+av*dt))/(2*dt)
            expected=-FU/C*change
            self.assertAlmostEqual(components(t,x,y,h,a,v,up)['uplink'],expected,delta=2e-4)

    def test_minute_difference_does_not_guarantee_rate(self):
        r=solve(error=15,n=2001)
        self.assertTrue(r['success'])
        self.assertLess(r['decline'],2)
        self.assertGreater(r['initial_rate_hz_per_min'],2)

    def test_positive_mixture_rate_decreases(self):
        rate=lambda t:60*(167.7/49.2*math.exp(-t/49.2)+39.08/1200*math.exp(-t/1200))
        values=[rate(t) for t in range(300,1801,30)]
        self.assertLess(values[0],2)
        self.assertTrue(all(a>b for a,b in zip(values,values[1:])))

    def test_continuous_certificate_not_just_grid_fit(self):
        c=certify()
        self.assertGreater(c['all_x_slack'],0)
        self.assertGreater(c['broad_nominal_lower_bound'],2.44)

    def test_wider_error_envelope_cannot_raise_minimum(self):
        a=solve(error=10,n=2001)['objective'];b=solve(error=15,n=2001)['objective']
        self.assertLessEqual(b,a+1e-6)

    def test_six_burst_constraints_are_satisfied(self):
        r=solve(error=10,n=2001)
        self.assertLess(r['max_violation'],1e-6)
        self.assertLess(max(abs(e) for e in r['errors']),10.000001)
        self.assertLessEqual(r['late_value'],20.000001)


if __name__=='__main__':unittest.main()
