# MIT 2026 Vermilion. WGS84, source constants from R7; distances NM.
import numpy as n
from pyproj import Geod,Transformer
from scipy.optimize import minimize
g=Geod(ellps='WGS84');t=Transformer.from_crs(4979,4978,always_xy=True)
s=n.array([18178354.271950262,38050848.0648473,393043.6546171822])
for l,p in [(94.4541,-33.8739),(87.8279,-37.94154)]:
 v=[]
 for h in [0,12192]:
  for dt in [-50,50]:
   L=37861969.395204665+149.896229*dt
   f=lambda x:g.inv(l,p,*x)[2]/1852
   c=lambda x:(n.linalg.norm(n.array(t.transform(*x,h))-s)-L)/1000
   z=minimize(f,[l,p],method='SLSQP',constraints={'type':'eq','fun':c},options={'ftol':1e-9,'maxiter':200})
   assert z.success and abs(c(z.x))<1e-6
   v.append(z.fun)
 print(min(v),max(v))
