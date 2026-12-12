"""Finite time-constant sensitivity for the R132 conditional warm-up model.
MIT Rose 2026. Numerical certificate includes all mixtures with tau<=600 s.
"""
import sys,json,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import brentq
from six_burst import solve
from satellite_model import early_nominal


def audit():
    _,nom=early_nominal()
    cases=[]
    for tau in [60,120,180,300,600,900,1100,1200,1800,3600,10000,100000]:
        c=solve(nominal=nom,asymmetric=(-28,18),slow_max=math.exp(-160.443/tau),objective_kind='rate',n=6001)
        c['maximum_tau_seconds']=tau;cases.append(c)
    critical=brentq(lambda tau:solve(nominal=nom,asymmetric=(-28,18),slow_max=math.exp(-160.443/tau),objective_kind='rate',n=6001)['objective']-2,900,1200,xtol=1e-5)
    c=next(c for c in cases if c['maximum_tau_seconds']==600)
    # Supporting dual uses only the first upper and second lower constraints.
    dual=c['dual'];b=-dual[0]+1e-5;a=-dual[7]
    assert max(abs(v) for i,v in enumerate(dual) if i not in [0,7])<1e-7
    xmax=math.exp(-160.443/600);p=300/160.443;m=89.444/160.443
    # h(x)=60/T*(-log(x))*x^p is increasing below exp(-1/p).
    # On the full domain it has one maximum; minima on an interval are at endpoints.
    n=1000000;lo=xmax*np.arange(n)/n;hi=xmax*(np.arange(n)+1)/n
    def h(x):
        ans=np.zeros_like(x);ok=x>0
        ans[ok]=60/160.443*(-np.log(x[ok]))*x[ok]**p
        return ans
    slack=float((np.minimum(h(lo),h(hi))-a*hi**m+b).min())-1e-12
    lower=a*(176-nom[1]-28)-b*(273-nom[0]+18)
    assert slack>0 and lower>2
    result=dict(cases=cases,grid_critical_tau_seconds=critical,
                certificate=dict(a=a,b=b,xmax=xmax,slack=slack,lower_bound_hz_per_min=lower,
                    condition='Nonnegative exponential mixtures with every time constant <=600 s; first residual upper206.7993926 Hz, second residual lower63.4495945 Hz.'))
    out=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True)
    (out/'timescale.json').write_text(json.dumps(result,indent=2)+'\n')
    print('critical tau',critical,'certificate',result['certificate'])
    return result


if __name__=='__main__':audit()
