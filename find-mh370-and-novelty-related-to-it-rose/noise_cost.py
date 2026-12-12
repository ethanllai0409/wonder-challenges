"""Convex least-squares cost of a settling condition, not a probability.

Variables are nonnegative exponential weights and six fitted residuals.
The QP uses an explicit residual block for a sparse Hessian. No trajectory
parameters are fitted. Reference sigma=4.3 Hz is descriptive only; short
burst correlations, model error, channel effects and selection are unknown.
MIT Rose 2026.
"""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
import scipy.sparse as sp
import clarabel
from satellite_model import early_nominal
from six_burst import TIMES,MEASURED,LATE


def fit(rate_cap=None,tail_cap=20.,shared_sigma=None,n=4001,first_ack=True):
    _,nom=early_nominal()
    t=TIMES if first_ack else TIMES[1:]
    d=(MEASURED-nom) if first_ack else (MEASURED-nom)[1:]
    x=np.unique(np.r_[np.linspace(1e-7,.99999,n),np.geomspace(1e-8,.99999,n//3)])
    M=x[None,:]**(t[:,None]/160.443)
    k=len(x);m=len(t);N=k+m+1
    # residual r=M*w - shared_bias - d; impose M*w - r - shared_bias=d.
    Aeq=sp.hstack([sp.csc_matrix(M),-sp.eye(m),-sp.csc_matrix(np.ones((m,1)))],format='csc')
    nonneg=sp.hstack([-sp.eye(k),sp.csc_matrix((k,m+1))],format='csc')
    tail=np.r_[x**(LATE/160.443),np.zeros(m+1)]
    extra=[tail];rhs=[tail_cap]
    if rate_cap is not None:
        rate=60/160.443*(-np.log(x))*x**(300/160.443)
        extra.append(np.r_[rate,np.zeros(m+1)]);rhs.append(rate_cap)
    if shared_sigma is None:
        # Fix common bias to zero with two inequalities.
        row=np.zeros(N);row[-1]=1
        extra.extend([row,-row]);rhs.extend([0.,0.])
    A=sp.vstack([Aeq,nonneg,sp.csc_matrix(np.array(extra))],format='csc')
    b=np.r_[d,np.zeros(k),rhs]
    diag=np.r_[np.zeros(k),np.ones(m)/4.3**2,0. if shared_sigma is None else 1/shared_sigma**2]
    P=sp.diags(diag,format='csc')
    q=np.zeros(N)
    settings=clarabel.DefaultSettings();settings.verbose=False
    settings.tol_gap_abs=1e-9;settings.tol_feas=1e-9;settings.max_iter=300
    result=clarabel.DefaultSolver(P,q,A,b,[clarabel.ZeroConeT(m),clarabel.NonnegativeConeT(k+len(extra))],settings).solve()
    v=np.array(result.x);w=v[:k];err=v[k:k+m]
    F=lambda s:float(np.dot(w,x**(s/160.443)))
    slope=float(np.dot(w,60/160.443*(-np.log(x))*x**(300/160.443)))
    atoms=[(float(z),float(a)) for z,a in zip(x,w) if a>1e-3]
    return dict(status=str(result.status),rate_cap=rate_cap,tail_cap=tail_cap,
                shared_sigma=shared_sigma,shared_bias=float(v[-1]),first_ack=first_ack,
                rms_hz=float(np.sqrt(np.mean(err**2))),sum_squares_hz2=float(np.dot(err,err)),
                descriptive_normalized_objective=float(np.dot(err,err)/4.3**2+(0 if shared_sigma is None else v[-1]**2/shared_sigma**2)),
                fitted_errors=err.tolist(),instantaneous_rate=slope,decline=F(300)-F(360),
                tail=F(LATE),atoms=atoms,
                residual_equation_error=float(np.max(np.abs(M@w-err-v[-1]-d))),
                minimum_weight=float(w.min()))


def main():
    cases=[fit(rate_cap=r,tail_cap=c,shared_sigma=s,first_ack=a)
           for r,c,s,a in [(None,20,None,True),(2,20,None,True),(2,10,None,True),
                            (2,30,None,True),(2,20,10,True),(2,20,25,True),
                            (2,20,None,False),(None,20,None,False)]]
    cases.extend([fit(rate_cap=2,n=n) for n in [1001,12001]])
    out=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True)
    (out/'noise_cost.json').write_text(json.dumps(cases,indent=2)+'\n')
    for c in cases:print(json.dumps({k:v for k,v in c.items() if k!='atoms'}))


if __name__=='__main__':main()
