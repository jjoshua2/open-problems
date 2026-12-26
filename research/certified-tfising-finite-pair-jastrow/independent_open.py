from collections import defaultdict
from itertools import product,combinations
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from functools import lru_cache
import json
D=Path("qmbl_tfi_pair_finite")
def readlog(f):
 lines=(D/f).read_text().splitlines();L,*w=map(int,lines[0].split()[1:]);sums={};holes=[]
 for s in lines[1:]:
  a=s.split()
  if a[0]=="HOLE":holes.append(tuple(map(int,a[1:])))
  else:sums[a[0]]=int(a[1])
 return L,tuple(w),sums,holes
def edge_geometry(L):
 sites=list(product(range(L),repeat=2));E=[[],[],[]]
 for u,v in combinations(sites,2):
  dr,dc=abs(u[0]-v[0]),abs(u[1]-v[1])
  if dr+dc==1:E[0].append((u,v))
  elif dr==dc==1:E[1].append((u,v))
  elif dr+dc==2 and (dr==0 or dc==0):E[2].append((u,v))
 assert len(E[0])==2*L*(L-1)and len(E[1])==2*(L-1)**2 and len(E[2])==2*L*(L-2)
 return sites,E
def brute(f):
 L,w,S,holes=readlog(f);sites,E=edge_geometry(L);ix={p:i for i,p in enumerate(sites)}
 ed=[[(1<<ix[u])|(1<<ix[v])for u,v in ee]for ee in E]
 vals=[];sig=[]
 for x in range(1<<(L*L)):
  A=1
  for k,ee in enumerate(ed):
   n=sum((x&m).bit_count()==1 for m in ee);A*=w[2*k]**(len(ee)-n)*w[2*k+1]**n
   if k==0:sig.append(len(ee)-2*n)
  vals.append(A)
 Z=sum(v*v for v in vals);NN=sum(v*v*s for v,s in zip(vals,sig))
 X=sum(v*vals[x^(1<<i)]for x,v in enumerate(vals)for i in range(L*L))
 assert S=={"Z":Z,"NN":NN,"X":X}
 print('alternate literal all bitflip',f,len(vals),'PASS',flush=True)
def calc(f):
 L,w,S,holes=readlog(f);assert L==8
 sites,edges=edge_geometry(L);N=1<<L;w2=[z*z for z in w]
 powers=[{(n,e):w2[2*k]**e*w2[2*k+1]**(n-e)for n in range(3*L+1)for e in range(n+1)}for k in range(3)]
 # Independent geometry arrays from unordered literal all-site pair enumeration (not formula offsets).
 @lru_cache(None)
 def row(hc):
  ee=[[(u[1],v[1])for u,v in e if u[0]==v[0]==0 and hc not in (u[1],v[1])]for e in edges]
  out=[];sig=[]
  for x in range(N):
   cnt=[sum(((x>>j)^(x>>k))&1==0 for j,k in e)for e in ee]
   out.append(powers[0][len(ee[0]),cnt[0]]*powers[2][len(ee[2]),cnt[2]])
   sig.append(2*cnt[0]-len(ee[0]))
  return out,sig
 @lru_cache(None)
 def near(ha,hb):
  ee=[[(u[1],v[1])for u,v in e if u[0]==0 and v[0]==1 and u[1]!=ha and v[1]!=hb]for e in edges]
  out=[];sig=[]
  for x in range(N):
   aa=[];ss=[]
   for y in range(N):
    n=[sum(((x>>j)^(y>>k))&1==0 for j,k in e)for e in ee]
    aa.append(powers[0][len(ee[0]),n[0]]*powers[1][len(ee[1]),n[1]])
    ss.append(2*n[0]-len(ee[0]))
   out.append(aa);sig.append(ss)
  return out,sig
 def far(v,hc):
  v=v[:]
  for k in reversed(range(L)):
   a,b=(1,1)if k==hc else (w2[4],w2[5]);step=1<<k
   for start in range(0,N,2*step):
    for i in range(start,start+step):
     x,y=v[i],v[i+step];v[i],v[i+step]=a*x+b*y,b*x+a*y
  return v
 @lru_cache(None)
 def half(hrow,hcol,obs):
  # Four physical rows far to seam, hrow internal index or -1.
  h=lambda i:hcol if i==hrow else -1
  W0,S0=row(h(0));W1,S1=row(h(1));A,ss=near(h(0),h(1))
  F=[[W0[s]*A[s][t]*W1[t]for s in range(N)]for t in range(N)]
  G=[[F[t][s]*(S0[s]+ss[s][t]+S1[t])for s in range(N)]for t in range(N)]if obs else None
  for j in (2,3):
   W,sig=row(h(j));A,ss=near(h(j-1),h(j))
   U=[[0]*N for _ in range(N)];V=[[0]*N for _ in range(N)]if obs else None
   hf=h(j-2)if h(j-2)>=0 else h(j)
   for t in range(N):
    a=far(F[t],hf);b=far(G[t],hf)if obs else None
    for u in range(N):
     k=A[t][u]*W[u];z=a[u]*k;U[u][t]=z
     if obs:V[u][t]=b[u]*k+z*(ss[t][u]+sig[u])
   F,G=U,V
  return F,G
 def join(hr,hc,obs):
  # Independent reflection-split join across seam middle rows3/4.
  FL,GL=half(hr,hc,obs) if hr>=0 else half(-1,-1,obs)
  FR,GR=half(-1,-1,obs) # reflected upper half (hole reps all hr<=3)
  C,sg=near(hc if hr==3 else -1,-1)
  # cross axial terms: row2→4 and row3→5, independently retain both
  A=[far(v,hc if hr==2 else -1)for v in FL]
  B=[far(v,hc if hr==3 else -1)for v in FR]
  if obs:
   AG=[far(v,-1)for v in GL];BG=[far(v,-1)for v in GR]
  Z=NN=0
  for t in range(N):
   for u in range(N):
    z=A[t][u]*B[u][t]*C[t][u];Z+=z
    if obs:NN+=C[t][u]*(AG[t][u]*B[u][t]+A[t][u]*BG[u][t])+z*sg[t][u]
  return Z,NN
 z,e=join(-1,-1,True);assert (z,e)==(S["Z"],S["NN"])
 # Independent exact D4 group action and orbit degrees.
 def orb(p):
  r,c=p
  return {(i,j)for a,b in ((r,c),(c,r))for i in (a,L-1-a)for j in (b,L-1-b)}
 seen=set();X=0;H={}
 for p in sites:
  if p in seen:continue
  o=orb(p);seen|=o;hr,hc=min(o);m=len(o)
  deg=[sum((hr,hc)in e for e in ee)for ee in edges]
  assert all([sum(v in e for e in ee)for ee in edges]==deg for v in o)
  H[hr,hc]=(m,*deg)
  zh,_=join(hr,hc,False)
  rec=next(v for v in holes if v[:2]==(hr,hc));assert rec[2:]==(m,*deg,zh)
  # incident weight equal*unequal raised to edge count
  p0=1
  for k,n in enumerate(deg):p0*= (w[2*k]*w[2*k+1])**n
  X+=m*zh*p0
 assert len(seen)==L*L and len(H)==len(holes)==10 and X==S["X"]
 print('alternate split half-seam full integer norm NN all holes X',f,'PASS',flush=True)
def prod(v):
 a=1
 for x in v:a*=x
 return a
if __name__=="__main__":
 brute("small.log");brute("small4.log")
 import sys
 for f in sys.argv[1:]:calc(f)
