import json,sys,numpy as np
from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter
from math import comb
from scipy.sparse import coo_matrix
P,B,E=(json.load(open(x))for x in sys.argv[1:4])
# P certified cases, B literal common gauges from byte-identical prior generator, E expected transfer.
base=B['base'];common=B['common']
assert len(common)==25
shapes=[(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
def key(t,at):
 c,op,i,j,ss=t
 return (op,tuple(sorted([at[i],at[j]])),tuple(sorted(at[k]for k in ss)))
def map_terms(terms,at):
 out=Counter()
 for t in terms:
  if all(k in at for k in [t[2],t[3],*t[4]]):out[key(t,at)]+=t[0]
 return {k:v for k,v in out.items()if v}
def perm_shape(a,b,flipx,flipy,trans=False):
 out={}
 for i,j in product(range(a),range(b)):
  u,v=(a-1-i if flipx else i,b-1-j if flipy else j)
  if trans:u,v=v,u
  out[3*i+j]=3*u+v
 return out
def rectper(a,b):
 return [perm_shape(a,b,x,y,z)for x,y,z in product([0,1],[0,1],range(2 if a==b else 1))]
for n,t in [('base',base)]+common:
 for p in rectper(3,3):
  assert map_terms(t,p)==map_terms(t,{i:i for i in range(9)})
def extra(c):return [(n,{tuple(map(int,k.strip('()').split(','))):v for k,v in T.items()})for n,T in c['extra']]
for C in P:
 for n,Z in extra(C):
  assert set(Z)==set(shapes)
  for (a,b),t in Z.items():
   at={3*i+j:3*i+j for i,j in product(range(a),range(b))}
   assert all(len(set(x[4]))==len(x[4]) and x[2] in at and x[3] in at and all(k in at for k in x[4])for x in t)
   for p in rectper(a,b):assert map_terms(t,p)==map_terms(t,at)
def clipped(L,M):
 # enumerate all center sites in physical rectangle padded one layer; same placements as top-left −2...L−1
 for x,y in product(range(-1,L+1),range(-1,M+1)):
  old={3*(i+1)+j+1:(x+i,y+j)for i,j in product([-1,0,1],repeat=2)if 0<=x+i<L and 0<=y+j<M}
  rows=sorted({p[0]for p in old.values()});cols=sorted({p[1]for p in old.values()})
  if len(rows)<=len(cols):
   a,b=len(rows),len(cols);new={3*i+j:(r,c)for i,r in enumerate(rows)for j,c in enumerate(cols)}
  else:
   a,b=len(cols),len(rows);new={3*i+j:(r,c)for i,c in enumerate(cols)for j,r in enumerate(rows)}
  assert set(old.values())==set(new.values());yield old,new,(a,b)
def geom(C,L,M):
 bc=Counter();hc=Counter();cc=Counter();g=[Counter()for _ in common];ex=extra(C);f=[Counter()for _ in ex]
 for old,new,shape in clipped(L,M):
  bc.update(map_terms(base,old));hc.update(old.values());cc[shape]+=1
  for z,(n,t)in zip(g,common):z.update(map_terms(t,old))
  for z,(n,t)in zip(f,ex):z.update(map_terms(t[shape],new))
 sites=list(product(range(L),range(M)));bonds=[(x,y)for x,y in combinations(sites,2)if sum(abs(a-b)for a,b in zip(x,y))==1]
 assert len(bonds)==2*L*M-L-M and bc==Counter({(op,e,()):6 for e in bonds for op in ['K','X']}) and hc==Counter({p:9 for p in sites})
 assert all(not any(z.values())for z in g)
 return not any(any(z.values())for z in f),cc
out=[]
for row in E:
 L,M=row['Lx'],row['Ly'];Pvals=[]
 for i,C in enumerate(P):
  ok,counts=geom(C,L,M)
  if ok:
   lower=F(sum(counts[s]*C['cut'][str(s)]for s in shapes)+9*C['mu']*(L*M//8),6*L*M*C['q'])
   Pvals.append((lower,i))
  print("geometry",i,L,M,ok)
 assert [[i,str(a)]for a,i in Pvals]==row['valid']
 lo,i=max(Pvals);assert (str(lo),i,str(lo*L*M))==(row['best'],row['case'],row['storage_total'])
 assert row['strict']==(lo>F(row['previous']))
print("all21 geometry target compatibility and seven transfer exact PASS")
def spinmasks(sites,u,d):
 a=[]
 for D in combinations(sites,d):
  dm=sum(1<<i for i in D)
  for U in combinations([i for i in sites if i not in D],u):
   a.append(sum(1<<i for i in U)|(dm<<9))
 return np.array(sorted(a),np.int64)
def car(w,acts):
 a=w.copy();sg=np.ones(len(a),np.int64)
 for i,c in acts:
  b=1<<i;assert np.all(((a&b)!=0)!=bool(c))
  sg*=1-2*(np.bitwise_count((a&(b-1)).astype(np.uint64))&1).astype(np.int64);a^=b
 return a,sg
def literal(A,sites,T):
 # exact direct spin-major CAR for all terms, aggregate same literal support before sparse assembly.
 dim=len(A);rr=[];cc=[];vv=[]
 def add(dst,src,z):
  if np.isscalar(z):z=np.full(len(src),z,np.int64)
  assert len(src)==len(dst)==len(z);rr.append(dst);cc.append(src);vv.append(z)
 for (op,(i,j),ss),g in T.items():
  if not g:continue
  hole=lambda k:(((A>>k)&1)==0)&(((A>>(9+k))&1)==0)
  sel=np.ones(dim,bool)
  for k in ss:sel &= hole(k)
  if op in ('H','HH'):
   idx=np.flatnonzero(sel&hole(i)&(hole(j) if op=='HH' else True));add(idx,idx,g)
  elif op=='X':
   for s in [0,9]:
    other=9-s;idx=np.flatnonzero(sel&(((A>>(i+s))&1)!=0)&(((A>>(j+other))&1)!=0))
    add(idx,idx,-2*g)
    y,sg=car(A[idx],[(i+s,0),(i+other,1),(j+other,0),(j+s,1)])
    dst=np.searchsorted(A,y);assert np.all(A[dst]==y);add(dst,idx,2*g*sg)
  elif op=='K':
   for a,b in [(i,j),(j,i)]:
    for s in [0,9]:
     idx=np.flatnonzero(sel&hole(a)&(((A>>(b+s))&1)!=0))
     y,sg=car(A[idx],[(b+s,0),(a+s,1)])
     dst=np.searchsorted(A,y);assert np.all(A[dst]==y);add(dst,idx,-g*sg)
  else:raise ValueError(op)
 if not rr:return np.zeros((dim,dim),np.int64)
 mat=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(dim,dim),dtype=np.int64).toarray()
 assert np.array_equal(mat,mat.T);return mat
def dd(A):
 assert np.array_equal(A,A.T)
 d=len(A);bound=int(np.max(abs(A),initial=0));assert bound*d*2<2**63
 return int(np.min(2*np.diag(A)-np.sum(abs(A),axis=1)))
def gram(A,S,buf):
 # independent triangular integer factor proposer; exact binary64 dot only under rigorous row-norm bound
 raw=np.rint(np.linalg.cholesky(A.astype(np.float64)-buf*np.eye(len(A)))*S)
 assert np.all(np.isfinite(raw)) and np.max(abs(raw))<2**31
 R=raw.astype(np.int64)
 assert int(np.max(abs(R)))**2*len(R)<2**63
 sq=np.sum(R*R,axis=1);rowmax=int(sq.max());assert rowmax<2**53
 Q=R.astype(np.float64)@R.astype(np.float64).T
 assert np.all(Q==np.rint(Q)) and int(np.max(abs(Q)))<=rowmax
 assert int(np.max(abs(A)))*S*S+rowmax<2**63
 D=A*S*S-Q.astype(np.int64)
 return D,dd(D)
def PSD(A):
 m=dd(A)
 if m>0:return m,1
 d=int(np.max(np.diag(A)));S=2**14
 while d*S*S>=2**52:S//=2
 for b in [10,20,30,40,50,60]:
  try:D,m=gram(A,S,b)
  except (AssertionError,np.linalg.LinAlgError):continue
  if m>0:return m,2
  mind=int(np.min(np.diag(D)))
  if mind<=0:continue
  d2=int(np.max(np.diag(D)));s2=2**14
  while d2*s2*s2>=2**52:s2//=2
  for q in [8,16,32,64]:
   try:_,m=gram(D,s2,max(1,mind//q))
   except (AssertionError,np.linalg.LinAlgError):continue
   if m>0:return m,3
 raise ArithmeticError('PSD failed')
for case,C in enumerate(P):
 ex=extra(C);marg=[]
 for a,b in shapes:
  act=tuple(3*i+j for i,j in product(range(a),range(b)));I={k:k for k in act}
  T=Counter()
  for op,pair,ss in map_terms(base,I):T[op,pair,ss]+=C['q'] if op=='K'else C['q']//10
  for n,terms in common+[(n,terms[(a,b)])for n,terms in ex]:
   for k,v in map_terms(terms,I).items():T[k]+=C['weights'][n]*v
  assert sum(abs(v)*2 for v in T.values())<2**62
  for h in range(len(act)+1):
   ne=len(act)-h;up=(ne+1)//2
   A=spinmasks(act,up,ne-up);assert len(A)==comb(len(act),ne)*comb(ne,up)
   Q=literal(A,act,T)
   Q-=np.eye(len(A),dtype=np.int64)*(C['mu']*h+C['cut'][str((a,b))])
   m,l=PSD(Q);marg.append(m)
   print('independent sector',case,a,b,h,len(A),m,l,flush=True)
 assert len(marg)==31;print('ALL31 independent exact PSD PASS',case,min(marg),flush=True)
