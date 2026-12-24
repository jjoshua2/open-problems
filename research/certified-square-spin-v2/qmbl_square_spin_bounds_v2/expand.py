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

def certify(M):
 # Revised exact verifier: propose Cholesky factors with sufficient diagonal reserve,
 # try alternative reserves without accepting any failure. The exact residual test is decisive.
 for sec,Q in w.sectors(M):
  assert np.array_equal(Q,Q.T);S=2**14
  while int(np.max(np.diag(Q)))*S*S>=2**52:S//=2
  success=False
  for reserve in (200,300,500,800,1200,100,50):
   try:R=np.rint(np.linalg.cholesky(Q.astype(float)-np.eye(len(Q))*reserve)*S).astype(np.int64)
   except np.linalg.LinAlgError:continue
   rs=np.zeros(len(R),dtype=np.int64)
   for k in range(0,len(R),256):
    t=R[:,k:k+256];assert int(np.max(abs(t)))**2*t.shape[1]<2**63;z=np.sum(t*t,axis=1);assert np.max(z)<2**53 and np.max(rs)<2**53;rs+=z
   assert np.max(rs)<2**53;rr=R.astype(float);G=rr@rr.T;assert np.array_equal(G,np.rint(G)) and np.max(abs(G))<2**53;assert int(np.max(abs(Q)))*S*S+int(np.max(rs))<2**63;D=Q*S*S-G.astype(np.int64);assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63;margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
   if margin>0:print('PSD',sec,len(Q),S,reserve,int(np.max(rs)),margin,flush=True);success=True;break
  assert success,sec

def replay(path):
 z=json.load(open(path));fs=z['forms'];validate(fs);p=np.array(z['p'],dtype=np.int64);q=z['q'];c=z['c'];assert list(w.W@p[:len(A)])==[24*q if g==(0,1) else 0 for g in w.groups];M=sum(int(x)*a for x,a in zip(p,A+[matrix(f) for f in fs]));certify(M-c*eye(N,dtype=np.int64,format='csr'));print('PROVEN',F(c,48*q),flush=True)
def run(degree,limit,base):
 z=json.load(open(base));fs=z['forms'];validate(fs);B=[matrix(f) for f in fs];oldp=np.array(z['p'],dtype=float)/z['q'];A0=A+B;v0=np.random.default_rng(905).standard_normal(N);M=sum(x*a for x,a in zip(oldp,A0));y,V=eigsh(M,k=4,which='SA',tol=2e-8,v0=v0,maxiter=3000);print('base spectrum',y/48,flush=True)
 candidates=gauges(degree);print('candidate gauges',len(candidates),flush=True);cache={};prior={frozenset(frozenset(canon(pp) for pp in ls) for ls in f) for f in fs};rank=[]
 for f in candidates:
  if frozenset(frozenset(canon(pp) for pp in ls) for ls in f) in prior:continue
  v=values(f,V,cache);rank.append((float(np.linalg.norm(v)),f))
 rank.sort(key=lambda x:x[0],reverse=True);new=[f for v,f in rank[:limit]];print('selected',[(v,len(f[0]),len(f[1])) for v,f in rank[:limit]],flush=True);validate(new)
 B1=[matrix(f) for f in new];allm=[a.astype(float) for a in A0+B1];W=w.W;q=100000;target=np.array([24*q if g==(0,1) else 0 for g in w.groups]);p0=np.r_[oldp,np.zeros(len(new))];counter=0;best=[float(y.min())/48,p0.copy()]
 def f(p):
  nonlocal counter
  M=sum(float(x)*a for x,a in zip(p,allm));y,V=eigsh(M,k=1,which='SA',v0=v0,tol=1e-8,maxiter=1200);v=V[:,0];grad=np.array([v@(a@v) for a in allm]);counter+=1
  if y[0]/48>best[0]:
   best[:]=[float(y[0]/48),p.copy()];json.dump({'p':p.tolist(),'forms':fs+new,'e':best[0]},open('best'+str(degree)+'.json','w'))
  if counter%5==1:print(counter,y[0]/48,best[0],flush=True)
  return -y[0]/48,-grad/48
 res=minimize(f,p0,jac=True,method='SLSQP',constraints=[{'type':'eq','fun':lambda p:W@p[:len(A)]-target/q,'jac':lambda p:np.c_[W,np.zeros((len(W),len(B)+len(B1))) ]}],bounds=[(-4,4)]*len(A)+[(-.4,.4)]*(len(B)+len(B1)),options={'maxiter':53,'ftol':1e-9});print('final',res.fun,res.success,'best',best[0],flush=True)
 p=np.rint(best[1]*q).astype(np.int64)
 for k in range(len(W)):
  ii=np.where(W[k])[0];i=ii[np.argmin(w.counts[ii])];d=int(target[k]-W[k]@p[:len(A)]);assert d%w.counts[i]==0;p[i]+=d//w.counts[i]
 assert np.array_equal(W@p[:len(A)],target);M=sum(int(x)*a for x,a in zip(p,A0+B1));e=eigsh(M.astype(float),k=1,which='SA',v0=v0,tol=1e-10,return_eigenvectors=False)[0];c=int(np.floor(e))-300;print('PROPOSAL',c,q,float(F(c,48*q)),flush=True)
 if F(c,48*q)>F(z['c'],48*z['q']):
  path='witness'+str(degree)+'.json';json.dump({'p':p.tolist(),'forms':fs+new,'c':c,'q':q},open(path,'w'));certify(M-c*eye(N,dtype=np.int64,format='csr'));print('PROVEN',F(c,48*q),path,flush=True)
 else:print('no improvement',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='verify':replay(sys.argv[2])
 else:run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
