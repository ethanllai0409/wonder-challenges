# MIT Rose 2026. All-x numerical certificate; conditional positive mixtures.
n=1000000
p,q,r,m=[v/160.443 for v in [300,360,860.893,89.444]]
a,b,c,d=.08002594742,.01765,.09253195754,.02882273427
def bound(i):
 l=i/n;h=(i+1)/n
 return l**p-h**q+b-a*h**m-d*h+c*l**r-1e-12
s=min(map(bound,range(n)))
v=a*80.5+d*47.5-b*199-c*20
print('all-x slack',s,'decline lower bound',v)
assert s>0 and v>2.44
