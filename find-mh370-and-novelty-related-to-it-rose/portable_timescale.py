# MIT Rose 2026. All mixtures with tau<=600; conditional residual envelopes.
from math import *
T=160.443;p=300/T;m=89.444/T
a,b=.08476163962339085,.012379589665344682
z=exp(-T/600);n=1000000
h=lambda x:0 if x==0 else -60/T*log(x)*x**p
def f(i):
 l=z*i/n;u=z*(i+1)/n
 return min(h(l),h(u))-a*u**m+b-1e-12
s=min(map(f,range(n)));v=a*63.4495944973-b*206.7993925535
print(s,v);assert s>0 and v>2.81
# A 1200-second slow mode admits a counterexample to extending that cap.
F=lambda t:167.7*exp(-t/49.2)+39.08*exp(-t/1200)
rate=60*(167.7/49.2*exp(-300/49.2)+39.08/1200*exp(-300/1200))
print(F(860.893),rate);assert F(860.893)<20 and rate<2
