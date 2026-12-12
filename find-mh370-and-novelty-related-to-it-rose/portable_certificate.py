# MIT, Rose 2026. Independent global derivative bound, not R134 interval code.
from math import *
n=1000000
p,q,r=300/160.443,360/160.443,860.893/160.443
a,b,c=.1107,.00345,.1138
g=lambda x:x**p-x**q-a*x+b+c*x**r
# On [0,1], |g'| <= p+q+a+c*r, since all exponents exceed 1.
K=p+q+a+c*r
margin=min(g((i+.5)/n) for i in range(n))-K/(2*n)-1e-12
print('all-x numerical certificate slack:',margin)
print('conditional decline lower bound:',a*47-b*199-c*20)
assert margin>0
