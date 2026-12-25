from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
import numpy as np, json, math
from scipy.sparse import coo_matrix
from scipy.linalg import cholesky
from pathlib import Path
import screen as S
q=100000
C=json.load(open('certificate.json'));sp=json.load(open('spin_trial.json'))
sel=C['selected']['4']['name'];assert all(z['name']==sel for z in C['selected'].values())
record=C['candidates'][sel];wts=[w*q//40 for w,_ in S.pbase]+[record['weights'][n]for n in S.full_names];terms0=[T for _,T in S.pbase]+S.full_G
terms=[(int(g*c),op,i,j,ks)for c,T in zip(wts,terms0)if c for g,op,i,j,ks in T]
def wrap(x,y):
 a,b=divmod(y,4);return ((x-4*a)%8,b)
V=set(product(range(8),range(4)));assert len(V)==32
def pair(a,b):return tuple(sorted((a,b)))
edge={}
for c,offs in [(10,((1,0),(0,1))),(3,((1,1),(1,-1))),(2,((2,0),(0,2)))]:
 es={pair(p,wrap(p[0]+dx,p[1]+dy))for p in V for dx,dy in offs}
 assert len(es)==64 and all(a!=b for a,b in es) and not(es&set(edge))
 edge.update({e:c for e in es})
nn={e for e,c in edge.items() if c==10}
patches=[tuple(wrap(x+a,y+b)for a,b in product(range(3),repeat=2))for x,y in V]
assert all(len(set(p))==9 for p in patches) and Counter(v for p in patches for v in p)==Counter({v:9 for v in V})
def cover(T):
 O=Counter()
 for p in patches:
  for c,op,i,j,k in T:O[(op,pair(p[i],p[j]),tuple(sorted(p[a]for a in k)))]+=int(c)
 return {k:v for k,v in O.items()if v}
for t in S.full_G:assert not cover(t)
got=cover(terms)
expected={('K',e,()):q*F(6)*{10:F(1),3:F(3,10),2:F(-1,5)}[c] for e,c in edge.items()}
expected.update({('X',e,()):q*F(6)*F(3,40)for e in nn})
assert got==expected
print('independent quotient signed global operator cover PASS',len(got),flush=True)
def build(h,N,T):
 ne=N-h;u=(ne+1)//2
 B=[]
 for o in combinations(range(N),ne):
  for up in combinations(o,u):
   dn=set(o)-set(up);m=sum(1<<i for i in up)+sum(1<<(N+i)for i in dn)
   phase=(-1)**sum(i<j for i in dn for j in up)
   B.append((m,phase))
 ix={m:i for i,(m,s)in enumerate(B)}
 def apply(m,ops):
  s=1
  for k,cr in ops:
   b=1<<k
   if bool(m&b)==cr:return None
   s*=(-1)**((m&(b-1)).bit_count());m^=b
  return m,s
 rr=[];cc=[];vv=[]
 for col,(m,sg)in enumerate(B):
  n=[((m>>i)&1)+((m>>(i+N))&1) for i in range(N)]
  z=[((m>>i)&1)-((m>>(i+N))&1) for i in range(N)]
  W=Counter()
  def add(c,res):
   if res is not None and res[0] in ix:
    j=ix[res[0]];W[j]+=c*res[1]*sg*B[j][1]
  for c,op,i,j,ks in T:
   if any(n[k] for k in ks):continue
   if op=='H':W[col]+=c*(1-n[i])
   elif op=='HH':W[col]+=c*(1-n[i])*(1-n[j])
   elif op=='K':
    for a,b in ((i,j),(j,i)):
     for t in(0,N):add(-c,apply(m,((b+t,False),(a+t,True))))
   elif op=='X':
    W[col]+=c*(z[i]*z[j]-n[i]*n[j])
    for a,b in ((i,j),(j,i)):add(2*c,apply(m,((b,False),(b+N,True),(a+N,False),(a,True))))
   else:raise ValueError(op)
  for i,v in W.items():
   if v:rr.append(i);cc.append(col);vv.append(v)
 A=coo_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(len(B),len(B))).tocsr();assert (A-A.T).nnz==0
 return A,B
def cert(A):
 # Independent larger shift 100 leaves margin in the frozen cuts; exact
 # dyadic Cholesky residual, fallback independent two-level if needed.
 for buffer in(100,150,200,50,25):
  try:
   S0=1<<14
   H=cholesky(A.astype(float)-buffer*np.eye(len(A)),lower=True);V=np.rint(H*S0).astype(np.int64);del H
   assert np.max(abs(V))<2**31 and len(V)*int(np.max(abs(V)))**2<2**63
   norms=int(np.max((V*V).sum(axis=1)));assert norms<2**53
   G=V.astype(float)@V.astype(float).T;assert np.array_equal(G,np.rint(G))
   for i,j in product((0,len(V)//2,len(V)-1),repeat=2):assert int(G[i,j])==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
   assert int(np.max(abs(A)))*S0**2+norms<2**62
   D=A*S0**2-G.astype(np.int64);assert np.array_equal(D,D.T)
   assert 2*len(D)*int(np.max(abs(D)))<2**63
   margin=int(np.min(2*np.diag(D)-np.abs(D).sum(axis=1)))
   if margin>0:return margin
  except np.linalg.LinAlgError:pass
 raise AssertionError('independent strict one-level failed')
for h in range(5):
 A,B=build(h,9,terms);a,b=S.build(h);R=sum(c*M for c,M in zip(wts,a+b)if c);assert (A-R).nnz==0
 D=A.toarray();D.flat[::len(D)+1]-=record['cuts'][h]
 margin=cert(D);print('alternate spin-separated CAR and exact Gram',h,len(B),margin,flush=True)
# Independent local count min: bounded multiplicity enumeration of h-count histogram,
# not dynamic sequence ordering.
for H in(1,2,4):
 vals=[]
 def rec(h,left,charge,value):
  if h==H:
   if charge==h*left:vals.append(value+left*record['cuts'][h])
   return
  for n in range(left+1):
   if n*h<=charge:rec(h+1,left-n,charge-n*h,value+n*record['cuts'][h])
 rec(0,32,9*H,0);L=F(min(vals),6*q*32);assert L==F(C['selected'][str(H)]['floor'])
 print('independent count histogram',H,L,flush=True)
# Direct independent tile physical bonds and spin moment contractions.
tiles=[tuple((x+a,y)for a,y in product(range(2),range(4)))for x in range(0,8,2)]
assert len(set(v for t in tiles for v in t))==32
which={v:(k,i)for k,t in enumerate(tiles)for i,v in enumerate(t)}
T=[({10:40,3:12,2:-8}[c],'K',i,j,())for i,j in combinations(range(8),2)for e in [pair(tiles[0][i],tiles[0][j])] if (c:=edge.get(e))]
T += [(3,'X',i,j,())for i,j in combinations(range(8),2)if pair(tiles[0][i],tiles[0][j])in nn]
seams=[(which[a],which[b])for a,b in nn if which[a][0]!=which[b][0]]
assert len(seams)==24
local={}
for h in range(5):
 A,B=build(h,8,T);v=np.array(sp['local'][str(h)]['q'],np.int64);assert len(B)==len(v)
 norm=sum(int(x)**2 for x in v);R=A.tocoo();num=sum(int(v[i])*int(c)*int(v[j])for i,j,c in zip(R.row,R.col,R.data))
 e=F(num,40*norm);n=[F(sum(int(a)**2*(((m>>i)&1)+((m>>(i+8))&1))for a,(m,sg)in zip(v,B)),norm)for i in range(8)]
 z=[F(sum(int(a)**2*(((m>>i)&1)-((m>>(i+8))&1))for a,(m,sg)in zip(v,B)),norm)for i in range(8)]
 assert e==F(sp['local'][str(h)]['E']) and n==list(map(F,sp['local'][str(h)]['n'])) and z==list(map(F,sp['local'][str(h)]['z']))
 local[h]=(e,n,z)
# Exact band a+b sqrt2: cos even integers, cos odd coefficient ±1/2.
def cos(a):return [(F(1),F(0)),(F(0),F(1,2)),(F(0),F(0)),(F(0),F(-1,2)),(F(-1),F(0)),(F(0),F(-1,2)),(F(0),F(0)),(F(0),F(1,2))][a%8]
def mul(x,y):return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def add(*v):return tuple(sum(x[i]for x in v)for i in (0,1))
def scale(v,a):return tuple(a*x for x in v)
T0=10**24;l=F(math.isqrt(2*T0*T0),T0);u=l+F(1,T0);assert l*l<=2<=u*u
band=[]
for a,b in product(range(8),repeat=2):
 if (a-b)%2:continue
 e=add(scale(add(cos(a),cos(b)),-2),scale(mul(cos(a),cos(b)),F(-6,5)),scale(add(cos(2*a),cos(2*b)),F(2,5)))
 band.append(e[0]+min(e[1]*l,e[1]*u))
band.sort();prefix=[F(0)]
for e in band:prefix.append(prefix[-1]+e)
for H in (1,2,4):
 d0=json.loads(Path(f'official/square_32_P_h{H}_J0.3_tp0.3_tpp-0.2.json').read_text(),parse_float=F)
 target=d0['params']['N_up']-d0['params']['N_dn'];rec=sp['claims'][str(H)]
 hs=rec['holes'];sg=rec['orientations'];assert sum(hs)==H and sum(s*((8-h)%2)for s,h in zip(sg,hs))==target
 e=sum(local[h][0]for h in hs)
 for (k,i),(j,b) in seams:e+=F(3,40)*(sg[k]*sg[j]*local[hs[k]][2][i]*local[hs[j]][2][b]-local[hs[k]][1][i]*local[hs[j]][1][b])
 assert e==F(rec['upper'])
 excl=[]
 for d in range((32-H)//2+1):
  x=prefix[32-H-d]+prefix[d]-F(6,5)*d
  if x>e:excl.append(32-H-2*d)
 assert excl==rec['twice_S_excluded']
 print('alternate product exact upper and higher precision distinct bands',H,e/32,excl,flush=True)
print('PASS all independent signed CAR, finite geometry, PSD, counting and high-spin')
