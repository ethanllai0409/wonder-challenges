# MIT Rose 2026. Conditional model counterexample, not historical flight evidence.
from math import exp
t=[0,89.444,89.944,93.943,151.443,160.443]
y=[273,176,175,172,144,143]
b=[84.20060745,84.55040550,84.55237705,84.56815191,84.79623975,84.83215080]
F=lambda s:186.6*exp(-s/61.5)+20.1*exp(-s/100000)
e=[F(s)-v+n for s,v,n in zip(t,y,b)]
rate=60*(186.6/61.5*exp(-300/61.5)+20.1/100000*exp(-300/100000))
print('errors',e,'tail',F(860.893),'rate',rate,'decline',F(300)-F(360))
assert min(e)>=-28 and max(e)<=18 and F(860.893)<=20 and rate<2
