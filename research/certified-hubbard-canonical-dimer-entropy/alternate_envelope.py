from pathlib import Path
exec(Path('exact.py').read_text().split('res=[]')[0])
from itertools import product
count=0
for T in map(F,["1/100","1/40","1/20","1/10","1/5","1/2"]):
 for r in R:
    id=r['id'];n,U=F(r['n']),F(r['U'])
    lines=[((A+l*E[id]/4)/(1-l*T/4),-(eta+l*U/4)/(1-l*T/4))for A,eta,l,w,z in arefs(n)if 1-l*T/4>0]
    env,starts=envelope(id,n,U,T)
    cuts=[F(0)]+[x for x in starts if 0<x<n*n/4]+[n*n/4]
    for x in cuts:
        expected=min(a+b*x for a,b in lines)
        a,b,*_=env[bisect_right(starts,x)];assert a+b*x==expected
        count+=1
    for a,b in zip(cuts,cuts[1:]):
        mid=(a+b)/2
        expect=min(v+m*mid for v,m in lines)
        v,m,*_=env[bisect_right(starts,mid)];assert v+m*mid==expect
        assert all((v+m*a)<=p+q*a and(v+m*b)<=p+q*b for p,q in lines)
        count+=1
print("all132 lower envelope exact breakpoints, intervals and active-line comparisons PASS",count)
# Matching incidence for six actual compatible square even meshes.
for L in [4,10,20,40,80,120]:
  edges=set()
  from collections import Counter
  counts=Counter()
  for dx,dy in [(1,0),(0,1)]:
   for p in range(2):
    sites=Counter()
    for i,j in product(range(L),repeat=2):
     if (i if dx else j)%2==p:
      a=(i,j);b=((i+dx)%L,(j+dy)%L);sites.update([a,b]);counts[tuple(sorted([a,b]))]+=1
    assert len(sites)==L*L and set(sites.values())=={1}
  assert len(counts)==2*L*L and set(counts.values())=={1}
print("independent literal periodic four-matching coverage PASS")
