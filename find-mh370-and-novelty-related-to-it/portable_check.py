# MIT, 2026 Vermilion. Angles relative to TOWARDS-satellite azimuth.
from math import *
from itertools import product
import random
k=1646652500/299792458;r=pi/180
def f(s,d,a,e=38.8):
 d,a,e=d*r,a*r,e*r
 v=(s*cos(d)*cos(a),s*cos(d)*sin(a),-s*sin(d));u=(cos(e),0,sin(e))
 return k*(sum(x*y for x,y in zip(u,v))-u[0]*v[0]),-k*s*sin(d)*sin(e),k*s*sin(d)*sin(e)*cos(a)
g=[f(s/3.6,d,a) for s,d,a in product((750,829,900),(5,8,19,20,25,45,90),range(0,360,5))]
random.seed(370)
g += [f(random.random()*300,random.random()*180-90,random.random()*360,random.random()*90) for _ in range(10000)]
print(len(g),max(abs(a-b) for a,b,c in g))
for a in (0,90,180):print(a,f(829/3.6,25,a))
