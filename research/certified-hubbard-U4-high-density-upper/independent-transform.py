import sys,time,resource,json,hashlib,math
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from functools import lru_cache
import numpy as np
import exact_generic as src
# Independently construct local 16x16 Clifford matrices from direct CAR
def act(x,k,add):
 if add==bool(x>>k&1):return None
 return x^(1<<k),(-1)**((x&((1<<k)-1)).bit_count())
def gact(x,g):
 m=g//2;add=not bool(x>>m&1);y,s=act(x,m,add)
 return y,s*(1j if g%2 and add else -1j if g%2 else 1)
def mon(k,x):
 p=1+0j
 for j in reversed(range(8)):
  if k>>j&1:x,z=gact(x,j);p*=z
 p*=1j**(k.bit_count()*(k.bit_count()-1)//2%4)
 return x,int(p.real),int(p.imag)
def gate(q):
 # A=[K,D] exact with K physical minus hopping, CAR direct
 A=[[0]*16 for _ in range(16)]
 for x in range(16):
  for a,b in [(0,1),(2,3),(1,0),(3,2)]:
   rr=act(x,a,False)
   if rr is None:continue
   y,s=rr;rr=act(y,b,True)
   if rr is None:continue
   y,t=rr;D=lambda z:sum((z>>i&1)*(z>>(i+2)&1)for i in (0,1))
   A[y][x]=-s*t*(D(x)-D(y))
 assert all(A[i][j]==-A[j][i]for i in range(16)for j in range(16))
 T=[[F(i==j)-q*A[i][j]for j in range(16)]+[F(i==j)+q*A[i][j]for j in range(16)]for i in range(16)]
 for k in range(16):
  p=next(i for i in range(k,16)if T[i][k]);T[k],T[p]=T[p],T[k];z=T[k][k];T[k]=[a/z for a in T[k]]
  for i in range(16):
   if i!=k:
    z=T[i][k];T[i]=[a-z*b for a,b in zip(T[i],T[k])]
 V=[x[16:]for x in T];d=math.lcm(*(x.denominator for row in V for x in row));W=np.array([[int(x*d)for x in row]for row in V],dtype=object)
 assert np.array_equal(W.T@W,d*d*np.eye(16,dtype=object))
 maps,D=src.gate_map(q,F(0));assert all(sum((W[k,i]*W[k,j]for k in range(16)))==d*d*int(i==j)for i in range(16)for j in range(16))
 # Build real/imag signed matrices; check every output exactly after conjugation.
 B=[]
 for k in range(256):
  R=np.zeros((16,16),dtype=object);I=np.zeros_like(R)
  for x in range(16):
   y,r,i=mon(k,x);R[y,x]=r;I[y,x]=i
  B.append((R,I))
 for k,(R,I) in enumerate(B):
  T0=W.T@R@W;T1=W.T@I@W;Q0=np.zeros_like(R);Q1=np.zeros_like(I)
  for j,z in maps[k]:Q0+=z*B[j][0];Q1+=z*B[j][1]
  assert np.array_equal(T0*D,Q0*d*d) and np.array_equal(T1*D,Q1*d*d)
 # Check gate commutes with site and spin permutations as signed CAR.
 for P in ((1,0,3,2),(2,3,0,1)):
  Q=np.zeros((16,16),dtype=object)
  for x in range(16):
   occ=[P[j]for j in range(4)if x>>j&1];y=sum(1<<j for j in occ);sg=(-1)**sum(z>w for i,z in enumerate(occ)for w in occ[i+1:]);Q[y,x]=sg
  assert np.array_equal(Q@W,W@Q)
 print('independent exact 256 local CAR conjugations, gate symmetry PASS',flush=True)
 return maps,D
def phase_ro(r):return r*(r-1)//2%4
def drop_bound(pairs):
 # Independent implementation of same deterministic grouping; verify anticommute explicitly.
 result=0
 pairs.sort(key=lambda kv:abs(kv[1]),reverse=True)
 for lo in range(0,len(pairs),128):
  G=[]
  for k,v in pairs[lo:lo+128]:
   for g in G:
    if all(((k.bit_count()*j.bit_count()-(k&j).bit_count())&1)==1 for j,_ in g):g.append((k,v));break
   else:G.append([(k,v)])
  for g in G:
   a=sum(v*v for _,v in g);r=math.isqrt(a);result+=r+(r*r!=a)
 return result
def transform(t,gm,cut):
 H={k:int(round((v/(1j**phase_ro(k.bit_count()))).real*4))for k,v in t.H.items()};D=4;error=F()
 for gi,(_,sg,loc,emb,mask) in enumerate(t.gates):
  gm0,d=gm;out=defaultdict(int);newD=D*d
  idx={x:i for i,x in enumerate(emb)}
  # Compute parity mask by counting active indices higher than each complement index, independent explicit sum.
  par={a:sum(1<<j for j in range(t.n*4)if sum((a>>k)&1 for k in range(j+1,t.n*4))%2) for a in emb}
  # Direct phase table from Hermitian Majorana order r=number of spectator factors modulo4.
  tbl=[]
  for a in emb:
   ac=a.bit_count();R=[]
   for b,z in gm0[idx[a]]:
    bb=emb[b];bc=bb.bit_count()
    ex=[]
    for rc in range(4):
     p=(phase_ro(rc+ac)-phase_ro(ac)+phase_ro(bc)-phase_ro(rc+bc))%4;assert p%2==0;ex.append((-1)**(p//2))
    R.append((bb,z,par[a]^par[bb],ex))
   tbl.append(R)
  for k,v in H.items():
   a=k&mask;rest=k^a
   if not a:out[k]+=v*d;continue
   r=rest.bit_count()%4
   for b,z,p,ex in tbl[idx[a]]:
    out[b|rest]+=v*z*ex[r]*(-1 if (rest&p).bit_count()%2 else 1)
  last=gi==len(t.gates)-1;bound=(cut*newD).numerator//(cut*newD).denominator;H={};dropped=[]
  for k,z in out.items():
   if not z:continue
   if last:
    ok=True
    for sp in (0,1):
     a=k>>(2*t.n*sp)&((1<<(2*t.n))-1);e=(a&sum(1<<(2*j)for j in range(t.n))).bit_count()
     if 2*e!=a.bit_count():ok=False;break
    if ok:H[k]=z
   elif abs(z)<=bound:dropped.append((k,z))
   else:H[k]=z
  error+=F(drop_bound(dropped),newD);D=newD
  print('independent gate',gi,'kept',len(H),'dropped',len(dropped),'err',float(error),flush=True)
 return H,D,error
if __name__=='__main__':
 conf=json.load(open('three_batch.json'));q=F(conf['q'][0]);gm=gate(q)
 layers=conf['layers'];cut=F(conf['cut']);cases=[conf]+[json.load(open(p))for p in conf['companions']]
 terms=[([(0,0)],'D'), ([(0,0),(1,0)],'K'), ([(1,0),(2,0)],'K'), ([(0,0),(0,1)],'K'), ([(0,1),(0,2)],'K')]
 # For each exact full-cell representative use same directed covariance enclosure, independently checked separately.
 cs=[src.cov(json.load(open(c['occupation'])),5)for c in cases]
 for ix,t0 in enumerate(terms):
  t=src.Term(t0,layers)
  H,d,er=transform(t,gm,cut)
  for c,cc in zip(cases,cs):
   v=src.expectation(t,H,d,er,cc);n=F(c['n']);expected=json.load(open(f'certified_{n.numerator}_{n.denominator}.json'))
   assert list(map(str,v))==expected['terms'][ix]
  print('ALL THREE exact term intervals independently matched',ix,len(H),float(er),'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
