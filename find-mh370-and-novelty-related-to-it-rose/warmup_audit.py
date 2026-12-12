"""Independent moment optimization for R134. MIT, Rose, 2026.

No trajectory inference: constraints are conditional residual envelopes from R133.
Positive mixtures F(t)=sum w*x**(t/T), 0<=x<=1, w>=0, include x=1
as an arbitrarily slow mode. Grid LPs are feasible upper bounds, not proofs.
The independent interval checker supplies a continuous lower certificate.
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize_scalar, brentq

T = 160.443
LATE = 860.893
OUT = Path(__file__).resolve().parent / 'results'


def certificate(a=.1107, b=.00345, c=.1138, start=300., width=60., bins=1000000):
    """Bound every x, including endpoints, by monotonic termwise intervals.

    a,b,c>=0 and f(x)>=a*x-b-c*x**r imply
    sum(w*f)>=a*B-b*A-c*C. Extra 1e-12 covers double rounding generously;
    this is a numerical certificate, not a formal exact-arithmetic theorem.
    """
    lo = np.arange(bins, dtype=float) / bins
    hi = (np.arange(bins, dtype=float)+1) / bins
    lb = lo**(start/T) - hi**((start+width)/T) - a*hi + b + c*lo**(LATE/T)
    k = int(lb.argmin())
    return {'minimum_interval_slack': float(lb[k])-1e-12,
            'worst_x_interval': [float(lo[k]),float(hi[k])], 'bins': bins,
            'coefficients':[a,b,c], 'lower_bound_hz': a*47-b*199-c*20}


def solve(error=10., cap=20., start=300., width=60., n=6001, asymmetric=None):
    # R134 rounds nominal residuals to 189 and 57 Hz; preserve those inputs.
    A, B = (189+error, 57-error) if asymmetric is None else asymmetric
    # Uniform x plus logarithmic endpoints covers both fast and slow modes.
    x = np.unique(np.r_[0.,1.,np.linspace(0,1,n),np.geomspace(1e-9,.999999,n//3)])
    obj = x**(start/T)-x**((start+width)/T)
    M = np.array([np.ones_like(x), -x, x**(LATE/T)])
    sol = linprog(obj, A_ub=M, b_ub=[A,-B,cap], bounds=(0,None), method='highs')
    if not sol.success:
        return {'success':False,'message':sol.message,'error':error,'cap':cap}
    atoms = [(float(z),float(w)) for z,w in zip(x,sol.x) if w>1e-7]
    F = lambda t: sum(w*z**(t/T) for z,w in atoms)
    return {'success':True,'error':error,'cap':cap,'start':start,'width':width,
            'A':A,'B':B,'objective':F(start)-F(start+width),
            'F0':F(0),'FT':F(T),'Flate':F(LATE),
            'atoms':[{'x':z,'weight':w,'tau_seconds':(-T/math.log(z) if 0<z<1 else None)} for z,w in atoms],
            'dual':sol.ineqlin.marginals.tolist(),
            'maximum_constraint_violation':max(0.,F(0)-A,B-F(T),F(LATE)-cap)}


def critical_error(cap=20., start=300.):
    return brentq(lambda e:solve(error=e,cap=cap,start=start,n=4001)['objective']-2,0,35,xtol=1e-7)


def main():
    OUT.mkdir(exist_ok=True)
    cert = certificate()
    assert cert['minimum_interval_slack']>0
    base = solve()
    assert base['objective'] >= cert['lower_bound_hz']-1e-6
    errors=[solve(error=e) for e in [0,5,7,10,12,15,18,28]]
    caps=[solve(cap=c) for c in [0,1,5,10,15,20,25,30,40,50]]
    windows=[solve(start=s) for s in [180,240,270,300,330,360,420,480,600]]
    # Holland's empirical error range is predicted-minus-measured [-28,+18].
    # observed-predicted warm-up residual then F = residual + model error.
    empirical = solve(asymmetric=(189+18,57-28))
    result={'certificate':cert,'base':base,'error_sweep':errors,'tail_sweep':caps,
            'window_sweep':windows,'empirical_error_bounds_case':empirical,
            'critical_symmetric_error_hz':critical_error(),
            'grid_convergence':[solve(n=n) for n in [1001,3001,12001,24001]]}
    (OUT/'warmup.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'certificate':cert,'base':base,'empirical_case':empirical,
                      'critical_error':result['critical_symmetric_error_hz'],
                      'error_objectives':[(r['error'],r['objective']) for r in errors],
                      'window_objectives':[(r['start'],r['objective']) for r in windows]},indent=2))


if __name__=='__main__': main()
