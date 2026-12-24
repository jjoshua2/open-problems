"""Original stoquastic weighted cluster certificates for square TFIsing.
Numeric optimization/eigensolves only propose positive integer vectors; exact scaled row sums certify PSD.
"""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import product,combinations
import json,sys,time
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
SCALE=1<<16
P=4
pos=list(product(range(P),repeat=2));idx={p:i for i,p in enumerate(pos)}
D4=[]
for sw,sx,sy in product((0,1),repeat=3):
 perm=[]
 for x,y in pos:
  if sw:x,y=y,x
  if sx:x=P-1-x
  if sy:y=P-1-y
  perm.append(idx[x,y])
 D4.append(perm)
def orb(p):return min(tuple(sorted(a[i] for i in p)) for a in D4)
def shape(p):
 out=[]
 for a in D4:
  xy=[pos[a[i]] for i in p];x0=min(x for x,y in xy);y0=min(y for x,y in xy);out.append(tuple(sorted((x-x0,y-y0) for x,y in xy)))
 return min(out)
classes=defaultdict(list)
for i,j in combinations(range(16),2):classes[tuple(sorted(abs(a-b) for a,b in zip(pos[i],pos[j]))),orb((i,j))].append((i,j))
keys=sorted(classes);groups=sorted(set(d for d,o in keys));Wpair=np.array([[len(classes[k]) if k[0]==g else 0 for k in keys] for g in groups],dtype=np.int64)
fields=defaultdict(list)
for i in range(16):fields[orb((i,))].append((i,))
fkeys=sorted(fields)
# Diagonal 4-spin Z products, compact shapes within 3x3; translation+D4 zero-average gauges.
local=defaultdict(list)
for ss in combinations(range(16),4):
 xy=[pos[i] for i in ss];x,y=zip(*xy)
 if max(x)-min(x)>2 or max(y)-min(y)>2:continue
 local[shape(ss),orb(ss)].append(ss)
by=defaultdict(list)
for (g,o),ss in sorted(local.items()):by[g].append(ss)
forms=[]
for g,ls in sorted(by.items()):
 for other in ls[1:]:forms.append([ls[0],other])
# Each descriptor is a list of (kind, subset, integer coefficient).
D=[ [('Z',s,-1) for s in classes[k]] for k in keys ]+[ [('X',s,-1) for s in fields[k]] for k in fkeys ]
D+= [ [('Z',s,len(ref)) for s in other]+[('Z',s,-len(other)) for s in ref] for ref,other in forms ]
NP=len(keys);NF=len(fkeys);W=np.zeros((len(groups)+1,len(D)),dtype=np.int64);W[:-1,:NP]=Wpair;W[-1,NP:NP+NF]=[len(fields[k]) for k in fkeys]

def descriptor_check():
 for ref,other in forms:
  assert ref and other and len({shape(s) for s in ref+other})==1
  for pp in (ref,other):
   assert len(set(pp))==len(pp)
   for a in D4:assert {tuple(sorted(a[i] for i in s)) for s in pp}==set(pp)
 for desc in D:
  c=Counter(((kind,tuple(sorted(s))),v) for kind,s,v in desc)
  for a in D4:assert Counter(((kind,tuple(sorted(a[i] for i in s))),v) for kind,s,v in desc)==c

def make(a,b,descs=D):
 # Clip original patch to top-left a x b; subgroup of D4 preserving clip, plus global flip.
 ss=[idx[x,y] for x,y in product(range(a),range(b))];ix={j:i for i,j in enumerate(ss)};ns=len(ss);M=1<<ns;states=np.arange(M,dtype=np.int64);mask=M-1
 perms=[ [ix[p[j]] for j in ss] for p in D4 if {p[j] for j in ss}==set(ss) ];assert len(perms)>0
 leader=states.copy()
 for p in perms:
  a0=sum(((states>>i)&1)<<j for i,j in enumerate(p));leader=np.minimum(leader,np.minimum(a0,a0^mask))
 reps,loc,sizes=np.unique(leader,return_inverse=True,return_counts=True);dim=len(reps);terms=[]
 for desc in descs:
  local=[(k,tuple(ix[j] for j in s),c) for k,s,c in desc if all(j in ix for j in s)]
  rows=[];cols=[];vs=[];diag=np.zeros(dim,dtype=np.int64)
  for k,s,c in local:
   if k=='Z':
    bit=sum(((reps>>j)&1) for j in s)&1;diag+=c*(1-2*bit)
   elif k=='X':
    assert len(s)==1;rows.extend(range(dim));cols.extend(loc[reps^(1<<s[0])]);vs.extend(c*sizes)
   else:raise ValueError(k)
  rows.extend(range(dim));cols.extend(range(dim));vs.extend(diag*sizes);Q=coo_matrix((vs,(rows,cols)),shape=(dim,dim),dtype=np.int64).tocsr();Q.eliminate_zeros();assert (Q-Q.T).nnz==0;terms.append(Q)
 return sizes,terms

def optimize(h,sizes,terms,previous=None):
 target=np.array([24 if g==(0,1) else 0 for g in groups]+[12*h],dtype=float)
 if previous is None:
  p0=np.zeros(len(D));p0[:NP][[k[0]==(0,1) for k in keys]]=1;p0[NP:NP+NF]=.75*h
 else:
  p0=previous.copy();p0[NP:NP+NF]*=target[-1]/(W@previous)[-1]
 assert np.max(abs(W@p0-target))<1e-7
 R=diags(1/np.sqrt(sizes));AA=[(R@a@R).tocsr() for a in terms];v0=np.ones(len(sizes));best=[-1e9,p0.copy()];counter=0
 # pre-scale multi gauges (larger coefficients) relative to bare terms
 scales=np.r_[np.full(NP,.3),np.full(NF,.3),np.full(len(forms),.02)]
 def fun(vv):
  nonlocal counter,v0
  p=p0+vv*scales;M=sum(float(x)*a for x,a in zip(p,AA));y,V=eigsh(M,k=1,which='SA',v0=v0,tol=2e-10,maxiter=1000);v=V[:,0];v0=abs(v);grad=np.array([v@(a@v) /12 for a in AA]);val=y[0]/12;counter+=1
  if val>best[0] and np.max(abs(W@p-target))<1e-6 and min(p[NP:NP+NF])>.01:best[:]=[val,p.copy()]
  if counter%10==1: print('opt',h,counter,val,best[0],flush=True)
  return -val,-grad*scales
 bounds=[]
 for i,x in enumerate(p0):
  lo,hi=(.02,8) if NP<=i<NP+NF else (-4,4) if i<NP else (-.4,.4)
  bounds.append(((lo-x)/scales[i],(hi-x)/scales[i]))
 res=minimize(fun,np.zeros(len(p0)),jac=True,method='SLSQP',bounds=bounds,constraints=[{'type':'eq','fun':lambda v:W@(p0+v*scales)-target,'jac':lambda v:W*scales}],options={'maxiter':50,'ftol':1e-10});print('optimized',h,best[0],res.success,flush=True)
 return best[1]

def integer_weights(p,h,q=100000):
 v=np.rint(p*q).astype(np.int64);target=np.array([24*q if g==(0,1) else 0 for g in groups]+[int(12*h*q)],dtype=np.int64);assert 12*h*q==target[-1]
 for k in range(len(W)):
  ii=np.where(W[k])[0];j=ii[np.argmin(W[k,ii])];d=int(target[k]-W[k]@v);assert d%int(W[k,j])==0;v[j]+=d//int(W[k,j])
 assert np.array_equal(W@v,target) and min(v[NP:NP+NF])>0
 return v.tolist(),q

def exact_ratio(Q,sizes,v):
 # Python arbitrary-precision integer products. Q=P^T H P, projected orbit columns unnormalized.
 assert len(v)==len(sizes) and min(v)>0 and (Q-Q.T).nnz==0
 Q=Q.tocsr();num=[]
 for i in range(len(v)):
  t=0
  for j,c in zip(Q.indices[Q.indptr[i]:Q.indptr[i+1]],Q.data[Q.indptr[i]:Q.indptr[i+1]]):
   if j!=i:assert c<=0
   t+=int(c)*int(v[j])
  num.append(t)
 den=[int(s)*int(x) for s,x in zip(sizes,v)]
 # A positive vector on every original basis state makes D_v(H-cI)D_v
 # symmetric diagonally dominant with nonnegative row sums; hence PSD.
 C=min((a*SCALE)//b for a,b in zip(num,den));assert all(a*SCALE>=C*b for a,b in zip(num,den))
 up=F(sum(int(x)*a for x,a in zip(v,num)),sum(int(x)*b for x,b in zip(v,den)))
 assert F(C,SCALE)<=up
 return C,up

def propose(Q,sizes):
 if len(sizes)==1:
  C,up=exact_ratio(Q,sizes,[1]);return C,up,[1]
 R=diags(1/np.sqrt(sizes));M=(R@Q@R).tocsr().astype(float);y,V=eigsh(M,k=1,which='SA',v0=np.ones(len(sizes)),tol=2e-12,maxiter=2000);v=abs(V[:,0])/np.sqrt(sizes);v/=max(v);v=np.maximum(1,np.rint(v*(1<<45))).astype(np.int64).tolist();C,up=exact_ratio(Q,sizes,v);return C,up,v

def mix(p,terms):return sum(int(x)*a for x,a in zip(p,terms) if x)

def replay(row,cache=None):
 if cache is None:cache={}
 p=row['p'];q=row['q'];h=F(row['h']);target=[24*q if g==(0,1) else 0 for g in groups]+[12*h*q];assert list(W@np.array(p,dtype=np.int64))==target and min(p[NP:NP+NF])>0
 for ab,rec in row['clips'].items():
  a,b=map(int,ab.split('x'));sizes,terms=cache.setdefault((a,b),make(a,b)) if (a,b) not in cache else cache[a,b];Q=mix(p,terms);C,up=exact_ratio(Q,sizes,rec['v']);assert C==rec['C'] and str(up)==rec['up'];print('CERT',h,ab,'dim',len(sizes),'floor',float(F(C,q*SCALE)),'width',float(up/q-F(C,q*SCALE)),flush=True)

def run(hs):
 descriptor_check();print('pair',NP,'field',NF,'four-Z gauges',len(forms),flush=True)
 cache={(a,b):make(a,b) for a in range(1,5) for b in range(a,5)};sizes,terms=cache[4,4];print('dimensions',{str(k):len(v[0]) for k,v in cache.items()},flush=True)
 rows=[];previous=None
 for h in hs:
  previous=optimize(float(h),sizes,terms,previous);p,q=integer_weights(previous,h);row={'h':str(h),'p':p,'q':q,'clips':{}}
  for (a,b),(ss,tt) in cache.items():
   Q=mix(p,tt);C,up,v=propose(Q,ss);row['clips'][f'{a}x{b}']={'C':C,'up':str(up),'v':v};print('CERT',h,a,b,float(F(C,q*SCALE)),float(up/q-F(C,q*SCALE)),flush=True)
  rows.append(row);json.dump(rows,open('square_witnesses.json','w'),separators=(',',':'));print('PERIODIC',h,F(row['clips']['4x4']['C'],12*q*SCALE),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='verify':
  descriptor_check();cache={}
  for row in json.load(open('square_witnesses.json')):replay(row,cache)
 else:run([F(x) for x in sys.argv[1:]])
