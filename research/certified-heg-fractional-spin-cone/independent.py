from fractions import Fraction as F
from math import isqrt,ceil
from functools import lru_cache
from bisect import bisect_left
from collections import Counter
from pathlib import Path
import numpy as np
import gzip,base64,json,hashlib
# Reuse independently verified shell convolution and exact Machin/cube arithmetic, not author's code.
s=Path('../qmbl_spin_neumann_audit/independent.py').read_text()
exec(s[s.index('def atan('):s.index('finite=json.load')])
D=json.load(open('anchors.json'));base=json.load(open('../qmbl_spin_neumann_audit/anchors.json'))
assert [{k:v for k,v in r.items()if k!='prior_slack'}for r in D]==base
prev=json.loads(gzip.decompress(base64.b64decode(Path('../qmbl_spin_neumann_audit/prior.b64').read_text())))['uniform']
P={r['id']:r for r in prev}
for r in D:
 assert F(r['prior_slack'])==F(P[r['id']]['prior_slack'])and F(r['slack'])==F(P[r['id']]['slack'])
print('34 exact parent spin and pre-chord charge anchors PASS',flush=True)
COLD={2:F(8749,7875),3:F(9,10)}
CNEW={2:F('1106103066708001/1000000000000000'),3:F('898334428208/1000000000000')}
def sqhi(x):return sqlo(x)+F(1,10**18)
def ln2_upper(n):
 z=F(1,3);s=F(0);v=z
 for j in range(n):s+=2*v/(2*j+1);v*=z*z
 return s+2*v/((2*n+1)*(1-z*z))
LN=ln2_upper(28);assert ln2_upper(100)<LN
def delta_tdl(d,r):
 if d==2:return CNEW[d]-4*sqlo(F(2))/(3*PH)
 hf=Thi-r*Xlo;u=F(61619,100000)
 tr=r*u+(1-r)*Tlo if r>=1 else u+F(9,10)*(1-r)
 return (min(hf,tr)-Tlo)/r+CNEW[d]
def charge(d,mu,delta):
 assert delta>=0
 ell=sqlo(PL*mu)if d==2 else cb(4*PL*mu/3)[0]
 vals=[]
 for j in range(3,16):
  b=F(j,48);qmax2=16*d*b*b
  a=2-CNEW[d]*sqhi(qmax2)if d==2 else 3-2*CNEW[d]*qmax2
  if a<=0:continue
  v=2*delta*(2*sqhi(F(d))/ell)**(d-1)/a
  kap=6*d*LN/(PL*b*ell)
  vals.append((ceilgrid(kap+sqhi(v)),b))
 return min(vals)
@lru_cache(None)
def candidate_grid(d,mu,ns):
 q,S=spec(d,ns);i=min(ns-1,int(mu/2));h=2*q[min(ns-1,3*i+3)]
 return tuple(range(h+1))if ns<300 else tuple(sorted({0,h,2*q[i],*(h*j//96 for j in range(97)),*(2*q[j]for j in range(max(0,i-8),min(ns,i+9)))}))
@lru_cache(None)
def difference(d,mu,ns,m):
 # all integer forward increments formed independently; vectorized bisection equivalent,
 # guard exact integer bounds and adjacent minimum conditions.
 q,S=spec(d,ns);q2=[2*x for x in q];inc=[q[i]+q[i+m]for i in range(ns-m)];out=[]
 for h in candidate_grid(d,mu,ns):
  k0=bisect_left(q2,h);g0=2*S[k0]-h*k0;k=bisect_left(inc,h)
  cost=2*(S[k]+S[k+m])-h*(2*k+m)-2*g0
  assert k==0 or inc[k-1]<h
  assert k==ns-m or inc[k]>=h
  if ns<300:assert cost==min(2*(S[j]+S[j+m])-h*(2*j+m)-2*g0 for j in range(ns-m+1))
  if cost>0:out.append((h,g0,cost))
 return out
@lru_cache(None)
def cone_costs(d,mu,ns,eta,finite):
 q,S=spec(d,ns);q2=[2*x for x in q]
 # Full scan every retained integer k, entirely int64 exact guarded small range.
 v=np.arange(ns+1,dtype=np.int64);s=np.array(S,dtype=np.int64)
 assert 2*max(S)+max(candidate_grid(d,mu,ns))*ns+2*max(S)<2**62
 out=[]
 for h in candidate_grid(d,mu,ns):
  k0=bisect_left(q2,h);g0=2*S[k0]-h*k0;g=2*s-h*v-g0
  assert np.min(g)==0
  if eta==1:cost=int(g[0]+np.min(g[1:]))
  else:
   R=int((1+eta)/(1-eta));assert F(R)==(1+eta)/(1-eta)
   k=np.arange(min(k0,ns//R)+1,dtype=np.int64);l=np.maximum(np.maximum(1,k0),R*k)
   assert int(l.max())<=ns
   cost=int(np.min(g[k]+g[l]))
   if not finite and R*k0>ns and int(g[ns])<cost:continue
  if finite and ns<=32: # Literal all ordered nonempty event pairs; no cone optimizer assumptions.
   brute=min(int(g[i]+g[j])for i in range(ns+1)for j in range(i,ns+1)if i+j>0 and j-i>=eta*(i+j))
   assert brute==cost
  if cost>0:out.append((h,g0,cost))
 return out
def bestval(candidates,budget,mu):
 best=F(1);hh=cc=None
 for h,g0,c in candidates:
  slack=2*budget-h*mu-2*g0;assert slack>=0
  v=slack/c
  if v<best:best,hh,cc=v,h,c
 return min(F(1),ceilgrid(best)),hh,cc
fd={r['id']:r for r in D};finite=json.load(open('finite_rows.json'));tdl=json.load(open('TDL_rows.json'));asym=json.load(open('asym_rows.json'))
for row in finite+tdl:
 d,mu,rs,eta=row['dim'],F(row['mu']),F(row['rs']),F(row['eta']);fin=row['scope']=='finite'
 if fin:
  r=fd[row['id']];N=r['N'];q,pref=spec(d,N//2+1,True);assert q[N//2-1]<q[N//2] and mu==F(N,2**d)
  ns=N//2;budget=F(2*pref[N//2],2**d)+F(r['slack'])*mu/alpha(d,N,True);delta=F(r['prior_slack'])/rs+CNEW[d]-COLD[d]
 else:
  ns=8*int(mu);budget=((F(1,2)if d==2 else Thi)+eub(d,rs))*mu/alpha(d,mu);delta=delta_tdl(d,rs)
  q,_=spec(d,ns);assert bisect_left([2*x for x in q],max(candidate_grid(d,mu,ns)))+2*mu<ns
 L1,b=charge(d,mu,delta);assert (L1,b)==(F(row['chargeL1']),F(row['b']))
 direct,h,c=bestval(cone_costs(d,mu,ns,eta,fin),budget,mu)
 best=F(1);chosen=oc=sc=None
 for j in range(1,16):
  a=F(j,16);k=ceil(a*mu)-1;m=ceil(eta*a*mu)
  # Exact integer threshold: low count X<a mu, otherwise event gives M>=eta*a mu.
  assert k<a*mu<=k+1 and m-1<eta*a*mu<=m
  occ=min(F(1),ceilgrid(L1/(2*(1-F(k,mu)))))
  spin=F(0)if m>ns else min(F(1),F(mu,m),bestval(difference(d,mu,ns,m),budget,mu)[0])
  v=min(F(1),occ+spin)
  if v<best:best,chosen,oc,sc=v,a,occ,spin
 assert (direct,h,c,best)==(F(row['direct']),row['h2'],row['cost2'],F(row['union'])),row
 assert tuple(None if x is None else str(x)for x in [chosen,oc,sc])==(row['alpha'],row['occ_cap'],row['spin_cap'])
 assert min(direct,best)==F(row['cap']) and row['strict']==(min(direct,best)<1) and row['union_strict']==(best<direct)
a3=5*Tlo/(9*sqhi(F(2)))
for row in asym:
 d,rs,eta=row['dim'],F(row['rs']),F(row['eta']);t=(1-eta)/(1+eta)
 if d==2:cost=eta*eta/(2*(1+eta*eta));union=eta*eta/2
 else:
  z=(1+t)/(1+cb(t)[0]**5);x=z*sqhi(z);cost=Tlo*(2-(1+t)*x)/3;union=a3*eta*eta
 assert cost>0 and union>0
 Dcap=min(F(1),ceilgrid(eub(d,rs)/cost));Ucap=min(F(1),ceilgrid(eub(d,rs)/union))
 assert (F(row['direct_cost_lower']),F(row['union_cost_lower']),F(row['direct']),F(row['union']),F(row['cap']),row['strict'],row['union_strict'])==(-ceilgrid(-cost),-ceilgrid(-union),Dcap,Ucap,min(Dcap,Ucap),min(Dcap,Ucap)<1,Ucap<Dcap)
for name,rows in [('finite',finite),('TDL',tdl),('asym',asym)]:
 print(name,len(rows),sum(r['strict']for r in rows),sum(r['union_strict']for r in rows),'PASS',flush=True)
print('PASS independent full integer cone minima, 34 source anchors, all344 direct/union rows and asymptotic stationary costs')
