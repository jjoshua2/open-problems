from pathlib import Path
import json
AUTHOR={"__name__":"author"}
exec(Path("verify.py").read_text(),AUTHOR)
H3={tuple(map(int,k.split(","))):v for k,v in json.loads(Path("h3_frozen_floors.json").read_text()).items()}

from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import comb,lcm,isqrt
import numpy as np,time
from scipy.sparse import coo_matrix,identity
# independent effective typed term construction by explicit combinatorics (no orbit index dependency).
def mp(a,b):return tuple(sorted((tuple(sorted(a)),tuple(sorted(b)))))
core=list(combinations(range(4),2))
G1=Counter();G2=Counter()
for e in core:G1[mp(e,e)]-=2
for e,f in combinations(core,2):
 if set(e)&set(f):G1[mp(e,f)]-=2
for i in range(4):G1[mp((i,4+i),(i,4+i))]+=1
for i,j in core:
 for a,b in ((i,j),(j,i)):G2[mp((i,j),(a,4+b))]-=1
 for k in set(range(4))-{i,j}:
  for arm in (i,j):G2[mp((i,j),(k,4+arm))]-=1
for i in range(4):
 for j in range(4):
  if i!=j:G2[mp((i,4+i),(j,4+i))]+=1
assert len(G1)==22 and len(G2)==48
for z,g in zip(AUTHOR["glist"],[G1,G2]):
 a=Counter()
 for j,k in z.items():
  for m in AUTHOR["orb"][j]:a[m]+=k
 assert a==g
# independent literal diamond site labels (A center coordinates in Z4, odd direction).
u=[tuple(int(i==j)for i in range(4))for j in range(4)]
zero=(0,0,0,0)
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
V=[(zero,i)for i in range(4)]+[(minus(u[i],u[j]),j)for i in range(4)for j in range(4)if i!=j]
assert len(set(V))==16
nodes=[(i,)for i in range(4)]+[tuple(range(4+3*i,7+3*i))for i in range(4)]
# physical product words always typed and symmetrized; canonical pair order safe only within type.
def typ(m):return "square"if m[0]==m[1]else "sym"if set(m[0])&set(m[1])else "disjoint"
def expand(G):
 C=Counter()
 for m,k in G.items():
  a,b=m
  assert len({i for e in m for i in e if i>=4})<=1
  for i,j in product(nodes[a[0]],nodes[a[1]]):
   for v,w in product(nodes[b[0]],nodes[b[1]]):
    n=mp((i,j),(v,w));C[typ(n),n]+=k
 return {q:k for q,k in C.items()if k}
def image(v,p,inv,t,L):
 x,i=v;a=tuple(x[j]for j in p);i=p.index(i)
 if inv:a=minus(minus(u[0],a),u[i])
 a=plus(a,t);assert sum(a)==0
 return tuple(x%L for x in a[:3])+(i,)
for L in (3,4):
 for G in (G1,G2):
  C=expand(G);counts=Counter()
  for p in permutations(range(4)):
   for inv in (False,True):
    for t in product(range(L),repeat=3):
     im=[image(v,p,inv,(*t,-sum(t)),L)for v in V];assert len(set(im))==16
     for (ty,m),k in C.items():
      q=mp(*[tuple(im[i]for i in e)for e in m])
      # explicit physical typed order no collisions
      assert typ(q)==ty
      counts[ty,q]+=k
  assert not any(counts.values())
  print("independent typed gauge folded",L,len(counts),flush=True)
 # same physical bond normalization: actual line graph of diamond graph A/B
 E=Counter()
 for t in product(range(L),repeat=3):
  x=(*t,-sum(t))
  A=[tuple(t)+(i,)for i in range(4)]
  # B_x+e0, incident A endpoints x+e0-ei
  B=[tuple(q%L for q in minus(plus(x,u[0]),u[i])[:3])+(i,)for i in range(4)]
  for T in (A,B):E.update(frozenset(e)for e in combinations(T,2))
 assert len(E)==12*L**3 and set(E.values())=={1}
 cnt=Counter()
 for t in product(range(L),repeat=3):
  for inv in (False,True):
   im=[image(v,tuple(range(4)),inv,(*t,-sum(t)),L)for v in V]
   for e in core:cnt["core",frozenset(im[i]for i in e)]+=1
   for i in range(4):
    for j in nodes[4+i]:cnt["spoke",frozenset((im[i],im[j]))]+=1
    for j,k in combinations(nodes[4+i],2):cnt["peripheral",frozenset((im[j],im[k]))]+=1
 for e in E:assert (cnt["core",e],cnt["spoke",e],cnt["peripheral",e])==(1,2,2)
 assert len(cnt)==3*len(E)
 print("independent typed base cover each bond core/spoke/peripheral 1/2/2",L,len(E),flush=True)
# H3 omission exact symbolic equality on all four omitted arm choices incl constants.
W,U,P=[AUTHOR[k]for k in ("W","U","Wper")];g1,g2=AUTHOR["dv"][2:]
def fullterms():
 C=defaultdict(F)
 for e in core:C[(e,)]+=W
 for i in range(4):C[((i,4+i),)]+=U
 for g,z in [(g1,G1),(g2,G2)]:
  for m,k in z.items():C[m]+=g*k
 return dict(C)
base=fullterms()
def omit(j):
 return {m:w*(F(3,4)if all(i<4 for e in m for i in e)else 1)for m,w in base.items()if j+4 not in {i for e in m for i in e}}
for m,w in base.items():assert sum(omit(j).get(m,0)for j in range(4))==3*w
assert [sum(i!=j for j in range(4))for i in range(4)]==[3]*4
print("literal omitted arm identity all typed terms PASS",flush=True)
# spin triple j multiplicity1,3,2,1 via exact tensor addition.
mult={0:1}
for _ in range(3):
 v=Counter()
 for j,n in mult.items():
  for k in range(abs(j-1),j+2):v[k]+=n
 mult=v
assert dict(mult)=={0:1,1:3,2:2,3:1} and sum((2*j+1)*m for j,m in mult.items())==27
# Independent reverse-k spin basis and sparse ladder action, exact matrix vs author.
def build(abc):
 spins=[1]*4+list(abc);h3=len(abc)==3;n=len(spins);C=omit(3)if h3 else base.copy()
 # C uses core1.. and arm4..6, omitted arm3 index7, okay.
 const=P*sum(F(a*(a+1),2)-3 for a in abc)
 den=lcm(const.denominator,*[(w/(2 if len(m)==1 else 8)).denominator for m,w in C.items()])
 S=[t for t in product(*(range(2*s+1)for s in spins))if sum(t)==sum(spins)]
 idx={v:i for i,v in enumerate(S)};M=len(S);ss=np.array(S,dtype=np.int16)
 # k asc = m desc, reverse of source m ascending
 metric=np.array([prodint(comb(2*s,k)for s,k in zip(spins,v))for v in S],dtype=np.int64)
 assert max(metric)<2**31
 cache={}
 def X(e):
  if e in cache:return cache[e]
  i,j=e;rr=[];cc=[];vv=[]
  for col,s in enumerate(S):
   ki,kj=s[i],s[j];mi=spins[i]-ki;mj=spins[j]-kj
   rr.append(col);cc.append(col);vv.append(2*mi*mj)
   # literal normalized-by-factorial lowering/raising action.
   if ki<2*spins[i]and kj>0:
    q=list(s);q[i]+=1;q[j]-=1;rr.append(idx[tuple(q)]);cc.append(col);vv.append((ki+1)*(2*spins[j]-kj+1))
   if ki>0 and kj<2*spins[j]:
    q=list(s);q[i]-=1;q[j]+=1;rr.append(idx[tuple(q)]);cc.append(col);vv.append((2*spins[i]-ki+1)*(kj+1))
  cache[e]=coo_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(M,M)).tocsr()
  return cache[e]
 A=identity(M,dtype=np.int64,format="csr")*int(const*den)
 guard=sum(abs(int(w*den/(2 if len(m)==1 else 8)))*(116 if len(m)==1 else 2*116**2)for m,w in C.items())+abs(int(const*den))
 assert guard<2**55
 for m,w in C.items():
  k=w*den/(2 if len(m)==1 else 8);assert k.denominator==1
  if len(m)==1:A+=int(k)*X(m[0])
  else:a,b=map(X,m);A+=int(k)*(a@b+b@a)
 A.eliminate_zeros()
 assert int(np.max(np.abs(A.data)))*int(max(metric))<2**62
 MA=A.multiply(metric[:,None]).tocsr();assert (MA-MA.T).nnz==0
 ad,am,ar,_,__,___,____,_____=AUTHOR["build"](abc)
 assert den==ad and np.array_equal(metric,am[::-1])and (A-ar.tocsr()[::-1,::-1]).nnz==0
 return den,S,idx,spins,metric,MA,A
def prodint(X):
 z=1
 for x in X:z*=x
 return z
# Independent character projection: BFS signed vertex orbits under generators. Sparse exact V columns.
def blocks(abc,S,idx,spins,metric,MA,A):
 n=len(spins);N=len(S);gens=[]
 gens.append(np.array([idx[tuple(2*s-k for s,k in zip(spins,v))]for v in S]))
 hits=defaultdict(list)
 for i,a in enumerate(abc):hits[a].append(i)
 for ii in hits.values():
  for i,j in zip(ii[::2],ii[1::2]):
   p=list(range(n));p[i],p[j]=p[j],p[i];p[4+i],p[4+j]=p[4+j],p[4+i]
   gens.append(np.array([idx[tuple(v[k]for k in p)]for v in S]))
 for g in gens:assert np.array_equal(g[g],np.arange(N))and np.array_equal(metric[g],metric)and (A[g][:,g]-A).nnz==0
 for i,j in combinations(range(len(gens)),2):assert np.array_equal(gens[i][gens[j]],gens[j][gens[i]])
 total=0
 for ch in product((-1,1),repeat=len(gens)):
  seen=set();cols=[]
  for x in range(N):
   if x in seen:continue
   D={x:1};Q=[x];ok=True
   for y in Q:
    for g,c in zip(gens,ch):
     z=int(g[y]);sg=D[y]*c
     if z in D:
      if D[z]!=sg:ok=False
     else:D[z]=sg;Q.append(z)
   seen.update(D)
   if ok:cols.append(D)
  if not cols:continue
  r=[];c=[];v=[];gg=[]
  for j,d in enumerate(cols):
   gg.append(sum(int(metric[i])for i in d))
   for i,x in d.items():r.append(i);c.append(j);v.append(x)
  assert len(set(r))==len(r) # disjoint orbits in one character
  ncol=len(cols);total+=ncol
  V=coo_matrix((np.array(v,dtype=np.int64),(r,c)),shape=(N,ncol)).tocsr()
  assert int(np.max(np.abs(MA.data)))*max(len(d)for d in cols)**2<2**62
  mat=(V.T@MA@V).tocoo();assert (mat.tocsr()-mat.T.tocsr()).nnz==0
  yield mat,gg
 assert total==N
# Directed alternative normalized entries, different factor scale and shift; exact standard binary64 product guard.
def psd(abc,cut):
 den,S,idx,spins,metric,MA,A=build(abc)
 margins=[];maxdim=0
 for B,gg in blocks(abc,S,idx,spins,metric,MA,A):
  n=len(gg);maxdim=max(maxdim,n);Q=1<<25;scale=Q**2
  E=defaultdict(lambda:[0,0])
  for i,j,v in zip(B.row,B.col,B.data):
   i,j,v=int(i),int(j),int(v);num=v*v*scale*scale;dd=den*den*gg[i]*gg[j]
   u=isqrt(num//dd);w=u+(u*u*dd<num)
   E[i,j]=[u,w]if v>=0 else[-w,-u]
  z=cut*scale;lo=z.numerator//z.denominator;hi=-(-z.numerator//z.denominator)
  for j in range(n):E[j,j][0]-=hi;E[j,j][1]-=lo
  assert all(E[j,i]==x for(i,j),x in list(E.items()))
  r,c=np.array(list(E.keys())).T;l,h=np.array(list(E.values()),dtype=np.int64).T
  # Cholesky proposes exact integer factor, 3e-5 shift (smaller than original 5e-5).
  P0=coo_matrix(((l.astype(float)+h.astype(float))/(2*scale),(r,c)),shape=(n,n)).toarray(order="F")
  P0.flat[::n+1]-=3e-5
  L=np.rint(np.linalg.cholesky(P0)*Q);del P0
  assert np.isfinite(L).all()and np.abs(L).max()<2**30
  Z=L.astype(np.int64);norm=max(sum(int(q)**2 for q in row)for row in Z)
  assert norm<2**53 # exact integer binary64 GEMM independent ordering/FMA.
  P=L@L.T;assert np.array_equal(P,np.rint(P));R=P.astype(np.int64);del P
  assert np.array_equal(R,R.T)
  for i,j in [(0,0),(n-1,n-1),(0,n-1),(n//2,n//3),(n//3,n//2)]:
   assert R[i,j]==sum(int(a)*int(b)for a,b in zip(Z[i],Z[j]))
  assert norm+max(int(np.max(np.abs(l))),int(np.max(np.abs(h))))<2**62
  d=r==c;p=R[r,c].copy();diag=np.empty(n,dtype=np.int64);diag[r[d]]=l[d]-p[d]
  np.abs(R,out=R);R[r[~d],c[~d]]=np.maximum(np.abs(l[~d]-p[~d]),np.abs(h[~d]-p[~d]));R.flat[::n+1]=0
  assert n*int(R.max())+int(np.max(np.abs(diag)))<2**63
  margin=int((diag-R.sum(axis=1,dtype=np.int64)).min());assert margin>0,(abc,n,margin)
  margins.append(margin)
 print("independent alternate exact PSD",abc,len(S),len(margins),maxdim,min(margins),str(cut),flush=True)
# use source frozen proposed cutoffs, not rerunning eigensolver. Exact all sectors.
for a,cut in H3.items():psd(a,F(cut))
dcount=tcount=0
for a in combinations_with_replacement(range(4),4):
 lb=sum(F(H3[a[:i]+a[i+1:]])for i in range(4))/3
 if lb<F("-1.637"):
  psd(a,F("-1.637"));dcount+=1
 else:tcount+=1;print("exact independent omission transfer",a,str(lb),flush=True)
assert len(H3)==20 and (dcount,tcount)==(20,15)
print("all40 direct and15 omissions PASS",flush=True)
