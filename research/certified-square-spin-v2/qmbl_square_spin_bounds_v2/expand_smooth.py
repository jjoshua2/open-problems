"""Extend original square-spin cluster by arbitrary short-range disjoint pair products."""
import sys,os,json,itertools
from collections import defaultdict
from fractions import Fraction as F
import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
sys.path.insert(0,os.path.join(os.path.dirname(__file__),'../qmbl_square_spin_bounds'))
import multispin as old
w=old.w;A=old.A;N=old.N
pairs={}
def P(a):
 a=tuple(a)
 if a not in pairs:pairs[a]=old.pair(*a)
 return pairs[a]
def canon(pp):return tuple(sorted(tuple(sorted(a)) for a in pp))
def globalshape(pp):
 out=[]
 for perm in w.perms:
  xy=[w.pos[perm[i]] for a in pp for i in a];mn=[min(a[k] for a in xy) for k in (0,1)];xy=[(a[0]-mn[0],a[1]-mn[1]) for a in xy];out.append(canon([tuple(xy[2*k:2*k+2]) for k in range(len(pp))]))
 return min(out)
def lc(pp):return min(canon([[p[i],p[j]] for i,j in pp]) for p in w.perms)
def matching(s):
 if not s:yield ();return
 a,*rest=s
 for i,b in enumerate(rest):
  for other in matching(rest[:i]+rest[i+1:]):yield canon(((a,b),)+other)
def gauges(degree=2):
 loc=defaultdict(set)
 for sites in itertools.combinations(range(16),2*degree):
  xy=[w.pos[i] for i in sites];xs,ys=zip(*xy)
  if max(xs)-min(xs)>2 or max(ys)-min(ys)>2:continue
  for pp in matching(list(sites)):loc[globalshape(pp),lc(pp)].add(pp)
 by=defaultdict(list)
 for (g,k),pp in sorted(loc.items()):by[g].append(sorted(pp))
 out=[]
 for gg,ls in sorted(by.items()):
  for other in ls[1:]:out.append([ls[0],other])
 return out
def validate(fs):
 for ref,other in fs:
  assert ref and other
  for pp in ref+other:assert len({i for a in pp for i in a})==2*len(pp)
  assert len({globalshape(pp) for pp in ref+other})==1
  for ls in (ref,other):
   S={canon(a) for a in ls};assert len(S)==len(ls)
   for p in w.perms:assert {canon([(p[i],p[j]) for i,j in pp]) for pp in S}==S

def matrix(f):
 ref,other=f
 def mk(ls):
  M=0
  for pp in ls:
   X=P(pp[0])
   for a in pp[1:]:X=X@P(a)
   M=M+X
  return M
 return mk(other)*len(ref)-mk(ref)*len(other)
def values(f,V,cache):
 # Every product has disjoint pairs. Evaluate its expectation without materializing its matrix.
 def val(pp):
  pp=canon(pp)
  if pp not in cache:
   U=V
   for a in pp:U=P(a)@U
   cache[pp]=np.sum(V*U,axis=0)
  return cache[pp]
 ref,other=f;return sum(val(a) for a in other)*len(ref)-sum(val(a) for a in ref)*len(other)

def replay(path):
 z=json.load(open(path));fs=z['forms'];validate(fs);p=np.array(z['p'],dtype=np.int64);q=z['q'];c=z['c'];assert list(w.W@p[:len(A)])==[24*q if g==(0,1) else 0 for g in w.groups];M=sum(int(x)*a for x,a in zip(p,A+[matrix(f) for f in fs]));w.certify(M-c*eye(N,dtype=np.int64,format='csr'));print('PROVEN',F(c,48*q),flush=True)
def run(degree,limit,base):
 z=json.load(open(base));fs=z['forms'];validate(fs);B=[matrix(f) for f in fs];oldp=np.array(z['p'],dtype=float)/z['q'];A0=A+B;v0=np.random.default_rng(905).standard_normal(N);M=sum(x*a for x,a in zip(oldp,A0));y,V=eigsh(M,k=4,which='SA',tol=2e-8,v0=v0,maxiter=3000);print('base spectrum',y/48,flush=True)
 candidates=gauges(degree);print('candidate gauges',len(candidates),flush=True);cache={};prior={frozenset(frozenset(canon(pp) for pp in ls) for ls in f) for f in fs};rank=[]
 for f in candidates:
  if frozenset(frozenset(canon(pp) for pp in ls) for ls in f) in prior:continue
  v=values(f,V,cache);rank.append((float(np.linalg.norm(v)),f))
 rank.sort(key=lambda x:x[0],reverse=True);new=[f for v,f in rank[:limit]];print('selected',[(v,len(f[0]),len(f[1])) for v,f in rank[:limit]],flush=True);validate(new)
 B1=[matrix(f) for f in new];allm=[a.astype(float) for a in A0+B1];W=w.W;q=100000;target=np.array([24*q if g==(0,1) else 0 for g in w.groups]);p0=np.r_[oldp,np.zeros(len(new))];counter=0;best=[float(y.min())/48,p0.copy()]
 scales=np.r_[np.ones(len(A))*.3,np.full(len(B),.015),np.full(len(B1),.006 if degree==3 else .015)]
 Q=np.c_[W,np.zeros((len(W),len(B)+len(B1))) ]
 # Smooth concave lower-envelope surrogate of low modes to reduce crossings.
 def f(vv):
  nonlocal counter
  p=p0+vv*scales;M=sum(float(x)*a for x,a in zip(p,allm));y,V=eigsh(M,k=5,which='SA',v0=v0,tol=2e-7,maxiter=1200);v=V; yy=y/48; tau=.0004;ex=np.exp(-(yy-yy.min())/tau);pwt=ex/ex.sum();val=yy.min()-tau*np.log(ex.sum());grad=np.array([np.sum(pwt*np.sum(v*(a@v),axis=0))/48 for a in allm]);counter+=1
  if yy.min()>best[0]:best[:]=[float(yy.min()),p.copy()]
  if counter%3==1:print(counter,yy.min(),best[0],val,flush=True)
  return -val,-grad*scales
 res=minimize(f,np.zeros(len(p0)),jac=True,method='SLSQP',constraints=[{'type':'eq','fun':lambda vv:Q@(p0+vv*scales)-target/q,'jac':lambda vv:Q*scales}],bounds=[(-3,3)]*len(p0),options={'maxiter':32,'ftol':1e-8});print('final',res.fun,res.success,'best',best[0],flush=True)
 p=np.rint(best[1]*q).astype(np.int64)
 for k in range(len(W)):
  ii=np.where(W[k])[0];i=ii[np.argmin(w.counts[ii])];d=int(target[k]-W[k]@p[:len(A)]);assert d%w.counts[i]==0;p[i]+=d//w.counts[i]
 assert np.array_equal(W@p[:len(A)],target);M=sum(int(x)*a for x,a in zip(p,A0+B1));e=eigsh(M.astype(float),k=1,which='SA',v0=v0,tol=1e-10,return_eigenvectors=False)[0];c=int(np.floor(e))-300;print('PROPOSAL',c,q,float(F(c,48*q)),flush=True)
 if F(c,48*q)>F(z['c'],48*z['q']):
  w.certify(M-c*eye(N,dtype=np.int64,format='csr'));path='witness_smooth'+str(degree)+'.json';json.dump({'p':p.tolist(),'forms':fs+new,'c':c,'q':q},open(path,'w'));print('PROVEN',F(c,48*q),path,flush=True)
 else:print('no improvement',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='verify':replay(sys.argv[2])
 else:run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
