"""MIT 2026 Vermilion. Standalone WGS84 audit of R4 coordinate context.
pip install pyproj==3.7.1 scipy==1.15.2
Data: Ashton et al 2014 Tables 2-4; R4 coordinates. Not a flight/impact fit.
"""
import json
from math import sin,cos,sqrt,pi
from scipy.optimize import minimize_scalar
from pyproj import Geod
r=pi/180;c=299792.458;g=Geod(ellps='WGS84')
def xyz(lat,lon,h=0):
 p,l=lat*r,lon*r;n=6378.137/sqrt(1-.0066943799901413165*sin(p)**2)
 return ((n+h)*cos(p)*cos(l),(n+h)*cos(p)*sin(l),(n*.9933056200098587+h)*sin(p))
def dist(a,b):return sqrt(sum((x-y)**2 for x,y in zip(a,b)))
t=569.416/600
s=tuple((2*t**3-3*t*t+1)*a+(t**3-2*t*t+t)*600*b+(-2*t**3+3*t*t)*d+(t**3-t*t)*600*e for a,b,d,e in zip((18177.5,38051.7,440),(.00160,-.00151,-.08188),(18178.4,38050.8,390.5),(.00150,-.00158,-.08321)))
L=c*(.0184+.495679)/2-dist(s,(-2368.8,4881.1,-3342))
def longitude(lat,h,L):
 a,b=64.5,120
 assert dist(s,xyz(lat,a,h))<=L<=dist(s,xyz(lat,b,h))
 for _ in range(55):
  m=(a+b)/2
  if dist(s,xyz(lat,m,h))>L:b=m
  else:a=m
 return (a+b)/2
out=[]
for name,p,l in [('hole6',-33.87390,94.45410),('hole7',-37.94154,87.82790)]:
 vals=[]
 for h in (0,3.048,6.096,9.144,12.192):
  for dt in (-50,-30,0,30,50):
   q=L+c*dt*.000001/2
   def f(x):return g.inv(l,p,longitude(x,h,q),x)[2]
   z=minimize_scalar(f,bounds=(-41,-24),method='bounded',options={'xatol':1e-11})
   assert z.success and z.fun<=min(f(-40+i*.1) for i in range(151))+.001
   signed=z.fun/1852*(1 if dist(s,xyz(p,l,h))>q else -1)
   vals.append(signed)
 out.append(dict(site=name,min_signed_nm=min(vals),max_signed_nm=max(vals),within20nm_all=all(abs(x)<20 for x in vals)))
print(json.dumps(out,indent=2))
