import weighted as w
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from collections import defaultdict
from fractions import Fraction as F
import json
A=w.build();N=len(w.b);b=w.b;lookup=w.lookup
# Each exchange operator is 4 S.S. Multiplication on disjoint pairs only.
def pair(i,j):
 neq=(((b>>i)^(b>>j))&1).astype(bool);src=np.where(neq)[0];return coo_matrix((np.r_[1-2*neq,np.full(len(src),2)],(np.r_[np.arange(N),lookup[b[src]^((1<<i)|(1<<j))]],np.r_[np.arange(N),src])),shape=(N,N),dtype=np.int64).tocsr()
# Simultaneous product of two disjoint exchanges; D4-symmetrized shape orbit.
def orb(pairs):
 return min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in pairs)) for p in w.perms)
def globalshape(pairs):
 pp=[[w.pos[i] for i in a] for a in pairs];out=[]
 for swap,sx,sy in w.product((False,True),repeat=3):
  a=[[(sx and -1 or 1)*(y if swap else x),(sy and -1 or 1)*(x if swap else y)] for ab in pp for x,y in ab];lo=[min(v[k] for v in a) for k in (0,1)];a=[tuple(v[k]-lo[k] for k in (0,1)) for v in a];out.append(tuple(sorted((tuple(sorted(a[:2])),tuple(sorted(a[2:]))))))
 return min(out)
local=defaultdict(set)
# All opposite edge products for nearby plaquettes/rectangles and two cross-diagonal bonds.
for u,v in w.product(range(4),repeat=2):
 for h,z in w.product(range(1,4),repeat=2):
  if u+h>=4 or v+z>=4:continue
  a,b0,c,d=[w.idx[x,y] for x,y in [(u,v),(u+h,v),(u,v+z),(u+h,v+z)]]
  for pp in [((a,b0),(c,d)),((a,c),(b0,d)),((a,d),(b0,c))]:
   pp=tuple(sorted(tuple(sorted(x)) for x in pp));local[globalshape(pp),orb(pp)].add(pp)
# zero-sum combinations among local placements of identical global shape. Avoid rational normalization, use integer cross counts.
by=defaultdict(list)
for (g,o),p in local.items():by[g].append(p)
B=[];forms=[]
for g,ls in sorted(by.items()):
 if len(ls)<2:continue
 ref=ls[0];mk=lambda p:sum(pair(*a)@pair(*b) for a,b in p);R=mk(ref)
 for other in ls[1:]:
  B.append(mk(other)*len(ref)-R*len(other));forms.append([sorted(ref),sorted(other)])
def validate_forms():
 for ref,other in forms:
  assert len(ref) and len(other)
  for pp in ref+other:
   assert len({i for a in pp for i in a})==4
  gg={globalshape(pp) for pp in ref+other};assert len(gg)==1
  for ls in (ref,other):
   S=set(ls)
   for p in w.perms:
    assert {tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in pp)) for pp in S}==S
 assert len(B)==len(forms)

def verify():
 validate_forms();z=json.load(open('multispin_witness.json'));assert json.loads(json.dumps(forms))==z['forms'];p=np.array(z['p'],dtype=np.int64);q=z['q'];c=z['c'];assert list(w.W@p[:len(A)])==[24*q if g==(0,1) else 0 for g in w.groups];M=sum(int(x)*a for x,a in zip(p,A+B));w.certify(M-c*eye(N,dtype=np.int64,format='csr'));print('PROVEN',F(c,48*q),flush=True)

if __name__=='__main__':
 import sys
 if len(sys.argv)>1 and sys.argv[1]=='verify':verify();sys.exit(0)
 print('gauges',len(B),flush=True)
 W=w.W;q=10000;target=np.array([24*q if g==(0,1) else 0 for g in w.groups]);old=json.load(open('witnesses.json'))[0];p0=np.r_[np.array(old['p'])/q,np.zeros(len(B))];allm=[x.astype(float) for x in A+B];counter=0
 # no recycling symmetry-limited v0; fixed full-support random seed for each call
 v0=np.random.default_rng(18).standard_normal(N)
 def f(p):
  global counter
  M=sum(float(x)*a for x,a in zip(p,allm));y,V=eigsh(M,k=1,which='SA',v0=v0,tol=2e-9,maxiter=1000);v=V[:,0];grad=np.array([v@(a@v) for a in allm]);counter+=1
  if counter%5==1:print(counter,y[0]/48,flush=True)
  return -y[0]/48,-grad/48
 res=minimize(f,p0,jac=True,method='SLSQP',constraints=[{'type':'eq','fun':lambda p:W@p[:len(A)]-target/q,'jac':lambda p:np.c_[W,np.zeros((len(W),len(B))) ]}],bounds=[(-3,3)]*len(A)+[(-.2,.2)]*len(B),options={'maxiter':45,'ftol':1e-10});print('result',res.fun,res.x.tolist(),res.success,flush=True)
 p=np.rint(res.x*q).astype(np.int64)
 for k in range(len(W)):
  ii=np.where(W[k])[0];i=ii[np.argmin(w.counts[ii])];d=int(target[k]-W[k]@p[:len(A)]);assert d%w.counts[i]==0;p[i]+=d//w.counts[i]
 assert np.array_equal(W@p[:len(A)],target);M=sum(int(x)*a for x,a in zip(p,A+B));e=eigsh(M.astype(float),k=1,which='SA',v0=v0,tol=1e-10,return_eigenvectors=False)[0];c=int(np.floor(e))-200;print('PROPOSAL',c,q,float(F(c,48*q)),flush=True)
 if F(c,48*q)>F(-3,4):
  w.certify(M-c*eye(N,dtype=np.int64,format='csr'));json.dump({'p':p.tolist(),'forms':forms,'c':c,'q':q},open('multispin_witness.json','w'));print('PROVEN',F(c,48*q),flush=True)
 else:print('not stronger than 5-site cross',flush=True)

