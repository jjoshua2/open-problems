from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
import sys,json
def dot(a,b):return sum(x*b.get(k,0)for k,x in a.items())
def car(x,ops):
 s=1
 for i,c in ops:
  if bool(x>>i&1)==c:return None,0
  s*=(-1)**((x&((1<<i)-1)).bit_count());x^=1<<i
 return x,s
def seed(q):
 N=q['X']*q['Y'];w=sorted(sum(1<<(2*i)for i in U)|sum(1<<(2*j+1)for j in D)for U in combinations(range(N),q['nu'])for D in combinations(sorted(set(range(N))-set(U)),q['nd']))
 out={}
 for x,c in zip(w,q['q']):
  U=[i for i in range(N)if x>>(2*i)&1];D=[i for i in range(N)if x>>(2*i+1)&1]
  b=sum(1<<i for i in U)|sum(1<<(N+i)for i in D)
  sg=(-1)**sum(i>j for i in U for j in D);out[b]=sg*c
 return out
def apply(q,E,N):
 ans=defaultdict(int)
 for x,c in q.items():
  for i,j in E:
   ui=x>>i&1;di=x>>(N+i)&1;uj=x>>j&1;dj=x>>(N+j)&1
   if ui*dj or di*uj:
    ans[x]-=2*c
    if ui:
     v,s=car(x,[(i,False),(N+i,True),(N+j,False),(j,True)])
    else:v,s=car(x,[(N+i,False),(i,True),(j,False),(N+j,True)])
    assert v is not None;ans[v]+=2*s*c
   for a,b in [(i,j),(j,i)]:
    if (x>>a&1)or (x>>(N+a)&1):continue
    for sp in [0,N]:
     y,s=car(x,[(b+sp,False),(a+sp,True)])
     if y is not None:ans[y]-=10*s*c
 return ans
B=json.load(open(sys.argv[1]));S=json.load(open(sys.argv[2]))
for m in S:
 z=next(z for z in B if (z['X'],z['Y'])==(m['X'],m['Y']))
 N=z['X']*z['Y'];Y=z['Y'];E=[(i,j)for i,j in combinations(range(N),2)if sum(abs(a-b)for a,b in zip(divmod(i,Y),divmod(j,Y)))==1]
 q=seed(z);norm=dot(q,q);energy=F(dot(q,apply(q,E,N)),10*norm)
 assert norm==int(m['Z'])==int(z['norm']) and energy==F(m['E'])==F(z['E'])
 n=[F(sum(v*v*((x>>i&1)+(x>>(N+i)&1))for x,v in q.items()),norm)for i in range(N)]
 sz=[F(sum(v*v*((x>>i&1)-(x>>(N+i)&1))for x,v in q.items()),2*norm)for i in range(N)]
 assert n==list(map(F,m['n']))==list(map(F,z['n'])) and sz==list(map(F,m['Sz']))==list(map(F,z['Sz']))
 for r in m['R']:
  sp,d=r['sp'],r['d'];L=[]
  for i in range(N):
   v={}
   for x,c in q.items():
    if d>0 and ((x>>i&1) or (x>>(N+i)&1)):continue
    y,s=car(x,[(i+sp*N,d>0)])
    if y is not None:v[y]=s*c
   L.append(v)
  HL=[apply(v,E,N)for v in L]
  assert [[str(dot(a,b))for b in L]for a in L]==r['G']
  assert [[str(dot(a,b))for b in HL]for a in L]==r['H']
 print('distinct spin-major CAR',m['X'],m['Y'],'all 4 choices of charge spin, full G/H/n/Sz PASS')
