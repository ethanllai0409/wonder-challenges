# MIT 2026 Vermilion. Conditional bounds, not a flight/impact model.
from math import sin,pi
from scipy.optimize import linprog
k=1646652500/299792458*sin(38.8*pi/180);dt=8.027
c=[-1,1,-1,1,1,-1]
A=[[0,0,1,-1,0,0],[0,0,-1,1,0,0]]
for cold,span,n in [(False,20,0),(True,20,0),(True,25.4,2),(True,25.4,10)]:
 b=[(260,260+span)]*2+([(17,136),(17,130)] if cold else [(0,0)]*2)+[(-28,18)]*2
 a=linprog(c,A_ub=A,b_ub=[6,0],bounds=b)
 z=linprog([-x for x in c],A_ub=A,b_ub=[6,0],bounds=b)
 assert a.success and z.success
 lo=184+a.fun-n;hi=184-z.fun+n
 assert abs(lo-(184-span-46-(6 if cold else 0)-n))<1e-8
 print(cold,span,n,'g:',lo/k/dt/9.80665,hi/k/dt/9.80665)
