from fractions import Fraction as F
from collections import defaultdict,Counter
import json,itertools,math,hashlib
from pathlib import Path
from geometry import graph,QH

def exp_bounds(x):
 assert 0<=x<=1
 s=F(1);a=F(1)
 for k in range(1,45):a*=x/k;s+=a
 a*=x/45
 return s,s+a/(1-x/46)
def ceilrat(x,n=14):
 return F(-((-x*10**n).numerator//(-x*10**n).denominator),10**n)
def values(z,h,k,bip,J,mom,T,R,eta=F(101,100)):
 s=eta*J/T
 al,au=exp_bounds(s*z/2); a=ceilrat(au)
 el,eu=exp_bounds(s);u=1-1/eu
 B=a*(1+u*R)**z;b=eta*B/T;r=h*b;p=2 if bip else 1
 if r>=1:return None
 last=k/h*r*r/(1-r**p)
 ret=sum(mom[m]*b**m for m in range(2,8))+mom[8]*b**8/(1-r**p)
 return a,u,B,r,last,ret
def verify(z,h,k,bip,J,mom,c):
 T,R=F(c['T']),F(c['R']);v=values(z,h,k,bip,J,mom,T,R);assert v
 a,u,B,r,last,ret=v
 closed=last if c['mode']=='last' else min(last,ret)
 assert (B+closed)/(1+u*R)<R
 # Direct replay all author frozen rational values, independently verify directed enclosure.
 a,u=F(c['a_upper']),F(c['tree_activity_upper'])
 al,au=exp_bounds(F(101,100)*J*z/(2*T));assert a>=au
 el,eu=exp_bounds(F(101,100)*J/T);assert u>=1-1/eu
 B=a*(1+u*R)**z;b=F(101,100)*B/T;r=h*b;p=2 if bip else 1
 last=k/h*r*r/(1-r**p);ret=sum(mom[m]*b**m for m in range(2,8))+mom[8]*b**8/(1-r**p)
 assert B==F(c['B']) and r==F(c['r'])<1 and last==F(c['last_return_sum']) and ret==F(c['return8_sum'])
 closed=last if c['mode']=='last' else min(last,ret)
 f=B+closed;child=f/(1+u*R)
 assert f==F(c['f_upper']) and child==F(c['child_f_upper']) and R-child==F(c['margin'])>0
 s=J/T;a0,u0=F(c['a_upper']),F(c['tree_activity0_upper'])
 el,eu=exp_bounds(s); assert u0>=1-1/eu
 B0=F(c['B0']);r0=F(c['r0']);a0=B0/(1+u0*R)**z
 al,au=exp_bounds(s*z/2);assert a0>=au and r0==h*B0/T<r and F(c['pair_prefactor'])==B0**2/(1-r0)**2
 return T
Z=json.load(open('thresholds.json'))
for row in Z['rows']:
 path=Path('official')/(row['instance'].split('/')[1]+'.json')
 raw=path.read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==row['source_sha']
 d=json.loads(raw,parse_float=F);N,E,H,*_=graph(d)
 adj=defaultdict(dict);xdeg=Counter()
 for i,j in E:xdeg.update((i,j))
 for (i,j),w in H.items():adj[i][j]=adj[j][i]=F(w,QH)
 z=max(xdeg.values());h=max(map(lambda a:sum(a.values()),adj.values()));k=max(max(a.values()) for a in adj.values());J=F(d['params']['J'])
 mom={m:F(0) for m in range(1,9)}
 for i in range(N):
  D={i:F(1)}
  for m in range(1,9):
   A=defaultdict(F)
   for x,v in D.items():
    for y,w in adj[x].items():A[y]+=v*w
   D=A;mom[m]=max(mom[m],D[i])
 bip=all(mom[m]==0 for m in (1,3,5,7))
 # actual graph bipartiteness independent BFS; odd shortest cycles may exceed 7
 color={};bip=True
 for i in range(N):
  if i in color:continue
  color[i]=0;Q=[i]
  for x in Q:
   for y in adj[x]:
    if y not in color:color[y]=1-color[x];Q.append(y)
    else:bip &= color[x]!=color[y]
 assert z==row['degree_exchange'] and h==F(row['weighted_hop_degree']) and k==F(row['max_hop']) and bip==row['hopping_bipartite']
 assert all(mom[m]==F(row['return_moments'][str(m)]) for m in range(2,9))
 T=min(verify(z,h,k,bip,J,mom,row['last']),verify(z,h,k,bip,J,mom,row['ret']))
 assert T==row['new_T']<row['old_T']
 print(row['instance'],T,flush=True)
for row in Z['generic_square']:
 mom={m:F(math.comb(m,m//2)**2 if m%2==0 else 0) for m in range(2,9)}
 for field in ['last','large_period_return8']:verify(4,F(4),F(1),row['bipartite'],F(row['J']),mom,row[field])
print('PASS alternate rational series and sparse adjacency exact replay',len(Z['rows']),len(Z['generic_square']),sum(r['old_T'] for r in Z['rows']),sum(r['new_T'] for r in Z['rows']))

# Independent direct bounded multiset enumeration; no Euler construction used.
from itertools import combinations_with_replacement
from collections import Counter

def direct_count(V,H,E,cap,marks=None):
 D=[a for e in H for a in (e,e[::-1])];wt=F(0);c=0
 H=tuple(H);E=tuple(E);T=F(8);s=F(101,100)*F(2,5)/T;h=F(101,100)/T
 target=Counter() if marks is None else Counter(marks[0]);
 if marks is not None:target.subtract(marks[1])
 for a in range(cap+1):
  for hs in combinations_with_replacement(D,a):
   div=Counter(x for x,y in hs);div.subtract(y for x,y in hs)
   if any(div[v]!=target[v] for v in V):continue
   for b in range(cap-a+1):
    for xs in combinations_with_replacement(E,b):
     sites=set(x for e in hs+xs for x in e)
     if marks is None:
      if 0 not in sites:continue
     else:sites|=set(marks[0])|set(marks[1])
     rem=set(sites);groups=[]
     while rem:
      q=[rem.pop()];g=set(q)
      for x in q:
       for i,j in hs+xs:
        y=j if i==x else i if j==x else None
        if y in rem:rem.remove(y);q.append(y);g.add(y)
      groups.append(g)
     if marks is None and len(groups)!=1:continue
     if marks is not None and any(not g.intersection(marks[0]+marks[1]) for g in groups):continue
     c+=1;w=h**a*s**b
     for u in Counter(hs).values():w/=math.factorial(u)
     for u in Counter(xs).values():w/=math.factorial(u)
     wt+=w
 return c,wt
# Independent 5-site mixed-hop graph with a triangular exchange-only link.
V=range(5);H=((0,1),(1,2),(2,3),(3,4));E=H+((0,2),(1,3),(2,4))
a,u,B,r,last,ret=values(4,F(2),F(1),True,F(2,5),{m:F(2)**m for m in range(2,9)},F(8),F(2))
# Use conservative last-return rather than dummy moment data.
assert (B+last)/(1+u*2)<2
c,w=direct_count(V,H,E,6);assert w<B+last
cp,wp=direct_count(V,H,E,6,((0,0),(2,2)));assert cp>0 and wp<B**2*r**4/(1-r)**2
cq,wq=direct_count(V,H,E,6,((0,1),(2,3)));assert cq>0 and wq<B**2*r**2/(1-r)**2
print('PASS independent direct mixed-graph exact coefficient sums',c,cp,cq)
