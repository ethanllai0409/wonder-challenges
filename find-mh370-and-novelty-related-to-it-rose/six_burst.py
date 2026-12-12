"""Conditional six-burst warm-up test; MIT, Rose 2026.

Measured R-channel times/BFOs from Malaysian published communications logs,
PDF pages 39-40 (1-based). Excludes unreliable first log-on request, and
T-channel transmissions whose channel properties differ. Nominal BFO is a
linear interpolation of R133's rounded predictions, not independent truth.
"""
import json
import sys
import numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scipy.optimize import linprog, brentq

TIMES=np.array([0.,89.444,89.944,93.943,151.443,160.443])
MEASURED=np.array([273.,176.,175.,172.,144.,143.])
NOMINAL=84.5+.5*TIMES/160.443
RESIDUAL=MEASURED-NOMINAL
LATE=860.893


def solve(error=10., cap=20., start=300., shared_bound=0., n=12001,
          nominal=NOMINAL, asymmetric=None, slow_max=1., tail_observation=False,
          objective_kind='decline'):
    x=np.unique(np.r_[0.,np.linspace(1e-7,slow_max,n),np.geomspace(1e-9,slow_max,n//4)])
    M=x[None,:]**(TIMES[:,None]/160.443)
    d=MEASURED-np.asarray(nominal)
    low,high=(-error,error) if asymmetric is None else asymmetric
    # F = measured-nominal + (predicted-measured) error.
    # Additional shared variable enters that error with the same sign at all times.
    rows=np.vstack([np.c_[M,-np.ones(len(TIMES))],np.c_[-M,np.ones(len(TIMES))]])
    bounds=np.r_[d+high,-d-low]
    tail=np.r_[x**(LATE/160.443),-1. if tail_observation else 0.]
    rows=np.vstack([rows,tail]);bounds=np.r_[bounds,cap]
    if objective_kind=='decline': cost=x**(start/160.443)-x**((start+60)/160.443)
    else:
        cost=np.zeros_like(x);nz=x>0
        cost[nz]=60/160.443*(-np.log(x[nz]))*x[nz]**(start/160.443)
    obj=np.r_[cost,0.]
    r=linprog(obj,A_ub=rows,b_ub=bounds,
              bounds=[(0,None)]*len(x)+[(-shared_bound,shared_bound)],method='highs')
    if not r.success:return {'success':False,'message':r.message}
    atoms=[(float(z),float(w)) for z,w in zip(x,r.x[:-1]) if w>1e-7]
    F=lambda t:sum(w*z**(t/160.443) for z,w in atoms)
    return dict(success=True,error=error,cap=cap,start=start,shared_bound=shared_bound,
                objective=float(r.fun),objective_kind=objective_kind,
                decline=F(start)-F(start+60),
                initial_rate_hz_per_min=sum(w*60/160.443*(-np.log(z))*z**(start/160.443) for z,w in atoms if z>0),
                shared=float(r.x[-1]),
                oscillator_values=[F(t) for t in TIMES],
                residuals=d.tolist(),errors=(np.array([F(t) for t in TIMES])-d-r.x[-1]).tolist(),
                late_value=F(LATE),atoms=atoms,
                max_violation=float(max(0,np.max(rows@r.x-bounds))),
                dual=r.ineqlin.marginals.tolist())


def main():
    out=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True)
    cases={
        'error_sweep':[solve(error=e) for e in [7,10,12,15,18,28]],
        'cap_sweep':[solve(cap=c) for c in [5,10,15,20,25,30]],
        'window_sweep':[solve(start=s) for s in [240,270,300,315,330,360]],
        'shared_error_sweep':[solve(error=7,shared_bound=b) for b in [0,5,10,15,28]],
        'empirical_error':solve(asymmetric=(-28,18)),
        'empirical_finite_slow_mode':solve(asymmetric=(-28,18),slow_max=.9999),
        'grid_convergence':[solve(n=n) for n in [2001,6001,24001]]}
    cases['rate_error_sweep']=[solve(error=e,objective_kind='rate') for e in [7,10,12,15,18,28]]
    cases['rate_window_sweep']=[solve(start=s,objective_kind='rate') for s in [240,270,300,315,330,360]]
    cases['rate_empirical']=solve(asymmetric=(-28,18),objective_kind='rate',slow_max=.9999)
    cases['critical_rate_error']=brentq(lambda e:solve(error=e,n=6001,objective_kind='rate')['objective']-2,10,28,xtol=1e-6)
    cases['critical_error']=brentq(lambda e:solve(error=e,n=6001)['objective']-2,10,20,xtol=1e-6)
    from satellite_model import early_nominal
    _,independent_nominal=early_nominal()
    cases['independent_nominal']=independent_nominal.tolist()
    cases['independent_nominal_cases']=[solve(error=e,nominal=independent_nominal,objective_kind=kind)
        for e in [10,15,28] for kind in ['decline','rate']]
    cases['independent_empirical_finite']=solve(nominal=independent_nominal,asymmetric=(-28,18),slow_max=.9999,objective_kind='rate')
    (out/'six_burst.json').write_text(json.dumps(cases,indent=2)+'\n')
    for key,rows in cases.items():
        if isinstance(rows,list) and (not rows or isinstance(rows[0],dict)):print(key,[(r.get('error'),r.get('cap'),r.get('start'),r.get('shared_bound'),r.get('objective')) for r in rows])
        else:print(key,rows)


if __name__=='__main__':main()
