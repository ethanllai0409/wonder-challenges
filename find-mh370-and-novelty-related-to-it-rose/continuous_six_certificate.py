"""Continuous (all decay constants) lower certificate from six-burst dual.

Interval powers use monotonicity and include a 1e-12 floating guard. The
extra constant .01765 deliberately relaxes the grid LP dual .01764286.
MIT Rose 2026. No claim these conditional envelopes describe the aircraft.
"""
import json
import numpy as np
from pathlib import Path


def certify(n=1000000):
    lo=np.arange(n,dtype=float)/n
    hi=(np.arange(n,dtype=float)+1)/n
    p,q,r=300/160.443,360/160.443,860.893/160.443
    m=89.444/160.443
    a,b,c,d=.08002594742,.01765,.09253195754,.02882273427
    # g=x^p-x^q +b-a*x^m-d*x+c*x^r >=0 for every x in [0,1].
    lb=lo**p-hi**q+b-a*hi**m-d*hi+c*lo**r-1e-12
    slack=float(lb.min())
    assert slack>0
    exact_bounds=(198.5,81.22125926341442,48.,20.)
    broad_bounds=(199.,80.5,47.5,20.)
    def bound(z):
        A,B,D,C=z
        return a*B+d*D-b*A-c*C
    out=dict(all_x_slack=slack,bins=n,coefficients=[a,b,c,d],
             nominal_interpolation_lower_bound=bound(exact_bounds),
             broad_nominal_lower_bound=bound(broad_bounds),
             broad_condition='Nominal BFO within 84..85.5 Hz at the three selected bursts; individual errors +/-10 Hz; F(860.893)<=20 Hz; positive exponential mixtures.')
    print(json.dumps(out,indent=2))
    return out


if __name__=='__main__':
    p=Path(__file__).resolve().parent/'results';p.mkdir(exist_ok=True)
    (p/'six_certificate.json').write_text(json.dumps(certify(),indent=2)+'\n')
