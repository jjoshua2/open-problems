import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from itertools import product
# Dimer basis: singlet, triplet 0, triplet +, triplet -.
U=np.array([[0,0,1,0],[1,1,0,0],[-1,1,0,0],[0,0,0,1]],float); U[:,:2]/=np.sqrt(2)
Z=np.diag([.5,-.5]); P=np.array([[0,1],[0,0.]]); I=np.eye(2)
spin=[[U.T@np.kron(a,I)@U for a in (Z,P,P.T)],[U.T@np.kron(I,a)@U for a in (Z,P,P.T)]]
T=[spin[0][k]+spin[1][k] for k in range(3)]
coords=list(product(range(3),repeat=2)); n=len(coords); ids={x:i for i,x in enumerate(coords)}
pows=4**np.arange(n); A=np.arange(4**n); digits=(A[:,None]//pows)%4; keep=(np.array([0,0,1,-1])[digits].sum(1)==0)&(A!=0); A=A[keep]; digits=digits[keep]; lookup=np.full(4**n,-1); lookup[A]=np.arange(len(A));
print('dim',len(A),flush=True)
# Group by symmetry: the patch centre's parity differs from corner? all even. Odd boundary dimers at edge midpoints.
# Global full space-group average maps any dimer to all dimers; any triangle to all triangles. Thus D=sum coefficients=6, T=sum coefficients=12.
tri=[]
for i,(u,v) in enumerate(coords):
 for sign in [-1,1]:
  a=(u,v+sign) if (u+v)%2==0 else (u+sign,v)
  if a in ids: tri.append((i,ids[a],0 if sign==1 else 1))
print('triangles',tri,flush=True)
# test D weighted by corner/edge/centre, T distributed by base class and apex class
classes=[sum(x==1 for x in c) for c in coords]; labels=sorted(set((classes[i],classes[j]) for i,j,s in tri)); mats=[]
for lab in labels:
 rows=[];cols=[];vals=[]
 for i,j,s in tri:
  if (classes[i],classes[j])!=lab: continue
  M=np.kron(T[0],spin[s][0])+.5*(np.kron(T[1],spin[s][2])+np.kron(T[2],spin[s][1]));
  for o,p in zip(*np.where(abs(M)>1e-12)):
   oi,oj=divmod(o,4); pi,pj=divmod(p,4); sel=np.where((digits[:,i]==pi)&(digits[:,j]==pj))[0]; dst=lookup[A[sel]+(oi-pi)*pows[i]+(oj-pj)*pows[j]]; assert (dst>=0).all(); rows.extend(dst);cols.extend(sel);vals.extend([M[o,p]]*len(sel))
 mats.append(coo_matrix((vals,(rows,cols)),shape=(len(A),)*2).tocsr());
weights=np.array([sum((classes[i],classes[j])==lab for i,j,s in tri) for lab in labels]); print('T groups',labels,weights,flush=True)
Dcol=np.stack([(digits[:,np.array(classes)==c]!=0).sum(1) for c in range(3)],axis=1); W=np.array([classes.count(c) for c in range(3)])
# Add zero-sum diagonal and spin gauges for equivalent displacement classes.
# Pair global orbits: nearest along axes, diagonal, straight distance two,
# knight displacement, long diagonal. Dimer parity and direction relative
# to its triangle pointing axis are respected: classify each pair by minimum
# under translations of even parity, X/Y reflection and glide swapping u,v.
from itertools import combinations
pairs=list(combinations(range(n),2))
def global_orbit(i,j):
 a,b=coords[i],coords[j]; out=[]
 for sw in [False,True]:
  for su in [-1,1]:
   for sv in [-1,1]:
    aa=(a[1],a[0]) if sw else a; bb=(b[1],b[0]) if sw else b
    displacement=(su*(bb[0]-aa[0]),sv*(bb[1]-aa[1])); parity=(sum(a)+int(sw))%2
    out += [(parity,*displacement),((sum(b)+int(sw))%2,-displacement[0],-displacement[1])]
 return min(out)
# Local orbits under X/Y and inversion; use unordered pairs.
def loc(i,j):
 out=[]
 for sx in [False,True]:
  for sy in [False,True]:
   def tr(k):
    u,v=coords[k];return ids[(2-u if sx else u,2-v if sy else v)]
   out.append(tuple(sorted((tr(i),tr(j)))))
 return min(out)
groups={}
for i,j in pairs:groups.setdefault(global_orbit(i,j),{}).setdefault(loc(i,j),[]).append((i,j))
def pairmat(pp,kind):
 if kind==0:return diags(sum((digits[:,i]!=0)*(digits[:,j]!=0) for i,j in pp)*1.)
 M=np.kron(T[0],T[0])+.5*(np.kron(T[1],T[2])+np.kron(T[2],T[1])); rows=[];cols=[];vals=[]
 for i,j in pp:
  for o,p in zip(*np.where(abs(M)>1e-12)):
   oi,oj=divmod(o,4);pi,pj=divmod(p,4);sel=np.where((digits[:,i]==pi)&(digits[:,j]==pj))[0];dst=lookup[A[sel]+(oi-pi)*pows[i]+(oj-pj)*pows[j]]; assert (dst>=0).all();rows.extend(dst);cols.extend(sel);vals.extend([M[o,p]]*len(sel))
 return coo_matrix((vals,(rows,cols)),shape=(len(A),)*2).tocsr()
gauge=[]
for gp in groups.values():
 pp=list(gp.values()); ref=pp[0]
 for kind in [0,1]:
  R=pairmat(ref,kind)/len(ref)
  for group in pp[1:]:gauge.append(pairmat(group,kind)/len(group)-R)
print('gauges',len(gauge),flush=True)
# Optimize fixed g PSD eigenvalue over positive weights, using derivative via Hellmann-Feynman.
g=.65228; v=None; calls=0
def f(p):
 global v,calls
 d=p[:3]; t=p[3:3+len(labels)]; q=p[3+len(labels):]; M=sum(x*m for x,m in zip(t,mats))*g+diags(Dcol@d)+sum(x*m for x,m in zip(q,gauge)); y,V=eigsh(M,k=1,which='SA',tol=1e-7,v0=v,maxiter=800); v=V[:,0]; y=y[0]; grad=np.r_[((v*v)@Dcol),[g*(v@(m@v)) for m in mats],[v@(m@v) for m in gauge]]; calls+=1; print(calls,y,p,flush=True);return -y,-grad
constraints=[{'type':'eq','fun':lambda p:W@p[:3]-6,'jac':lambda p:np.r_[W,np.zeros(len(labels)+len(gauge))]}, {'type':'eq','fun':lambda p:weights@p[3:3+len(labels)]-12,'jac':lambda p:np.r_[np.zeros(3),weights,np.zeros(len(gauge))]}];
p=np.r_[np.array([.19253567,.65173045,2.62293549,.29826155,.58012175,1.76686384,2.476]),np.zeros(len(gauge))]; p[:3]*=6/(W@p[:3]);p[3:7]*=12/(weights@p[3:7]); res=minimize(f,p,jac=True,method='SLSQP',bounds=[(.03,3)]*7+[(-3,3)]*len(gauge),constraints=constraints,options={'maxiter':45,'ftol':1e-8});print(res,flush=True)
