# Direct 3-variable rational LP certificate, no author projection or bisection.
# Floating LP only proposes active rows; every returned primal/dual witness exact.
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from pathlib import Path
from math import floor,ceil
import json,sys,hashlib
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import I,PI,cos,exp,log,expand
P=Path('qmbl_hubbard_pressure_joint_audit')
def blob(p):
 b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
for name,sha in [('author.py','d97c6756a0ce024a77d38addb785955955d893b1'),('refs.json','514becbef5ed1d57918e79829ad95b517159493f'),('rows.json','d32c39a2552a20b9820c58f74f9bce57101da315'),('direct_rows.json','704853fabc086d0cebc948f2c59af176ff61b8a9'),('free.json','1cfd6844434ac7808dea6d1682e58ca509af6169')]:assert blob(P/name)==sha
assert blob(Path('qmbl_hubbard_gt_patch/combined.json'))=='c661d20a65d8553da598f8132d19e557e9537ec5'
assert blob(Path('qmbl_hubbard_gt_doped/combined.json'))=='54086d1a70d25c6cbfa3817c9b59952529c3afca'
R={}
for p in ['qmbl_hubbard_gt_patch/combined.json','qmbl_hubbard_gt_doped/combined.json']:
 for r in json.load(open(p)):
  R[F(r.get('n',1)),r['U'],F(r['T'])]=tuple(map(F,[r['old_combined'],r['new_combined'],r['upper']]))
# Matched official registry exact anchors, one intentionally outward decimal.
G={(F(1),2):('-1.354463625','-1.1483222'),(F(1),4):('-1.08778831','-.8086979'),(F(1),6):('-.85394084','-.61343'),(F(1),8):('-.68915834','-.48756'),(F(1),12):('-.49138667','-.34140'),(F('.3'),4):('-.934011917','-.86609'),(F('.3'),8):('-.93372841','-.81877'),(F('.6'),4):('-1.3431802722113284','-1.13134'),(F('.6'),8):('-1.250316562360665','-.92522784'),(F('.875'),2):('-1.426714758439404','-1.24442'),(F('.875'),4):('-1.254339563','-.94206879'),(F('.875'),6):('-1.077623566','-.7441456635'),(F('.875'),8):('-.95859209','-.580227'),(F('.875'),12):('-.82801446','-.537201893')}
G={k:tuple(map(F,v))for k,v in G.items()}
assert G[F('.6'),4][0]<=F(-805908163326797,600000000000000)
KF={F(1):F('-1.62113894'),F('.3'):F('-.93884351'),F('.6'):F('-1.437416399'),F('.875'):F('-1.607771556')}
free={tuple(map(F,k.split(':'))):F(v)for k,v in json.load(open(P/'free.json')).items()}
refs=json.load(open(P/'refs.json'))
assert all(len(refs[str(n)])==143 for n in KF)
assert all(F(r[0])>0 and F(r[2])>=0 for n in KF for r in refs[str(n)])
author=json.load(open(P/'rows.json'))
def ce(x,m=10**12):return F(ceil(x*m),m)
def fl(x,m=10**6):return F(floor(x*m),m)
@lru_cache(None)
def constraints(n,u,t,kind):
 # coordinates d,s,k. A*x <= b.
 p=n/2;d0=p*p;H=ce((-2*(p*log(p)+(1-p)*log(1-p))).upper())
 A=[];B=[]
 def add(x,y,z,b):
  A.append(tuple(map(F,(x,y,z))));B.append(F(b))
 add(-1,0,0,0);add(1,0,0,d0);add(0,-1,0,0);add(0,1,0,H)
 add(0,0,-1,-KF[n]);add(0,0,1,0);add(u,0,1,u*d0)
 for (m,v),(a,b) in G.items():
  if m!=n:continue
  add(-v,0,-1,-a)
  if n==1:add(v,0,-1,-a+F(v,2))
 if kind=='baseline':fu=G[n,u][1]
 else:
  fu=R[n,u,t][2]
  for (m,v,w),r in R.items():
   if m!=n:continue
   a=r[0 if kind=='old' else 1];add(-v,w,-1,-a)
   if n==1:add(v,w,-1,-a+F(v,2))
  for (m,w),a in free.items():
   if m==n:add(0,w,-1,-a)
 add(u,-t,1,fu)
 # independent direct expansion of cross entropy, not author's projected lower-k planes.
 for i in range(1,65):
  x=d0*i/64
  l0=-log(1-n+x).lower();l1=-log(p-x).lower();l2=-log(x).lower()
  add(-(l0-2*l1+l2),1,0,(1-n)*l0+n*l1)
 for a,eta,lam,_,_ in refs[str(n)]:
  a,eta,lam=map(F,(a,eta,lam))
  add(eta,1,-lam/4,a)
 return A,B,H
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def det(M):return dot(M[0],cross(M[1],M[2]))
def solve(M,r):
 d=det(M)
 if d==0:return None
 return tuple(det([tuple(r[i] if j==k else M[i][j]for j in range(3))for i in range(3)])/d for k in range(3))
def transpose(M):return tuple(zip(*M))
def clip_polygon(P,a,b,r):
 if not P:return []
 out=[]
 for x,y in zip(P,P[1:]+P[:1]):
  u=r-a*x[0]-b*x[1];v=r-a*y[0]-b*y[1]
  if u>=0:out.append(x)
  if (u<0<v)or(v<0<u):
   q=u/(u-v);out.append((x[0]+q*(y[0]-x[0]),x[1]+q*(y[1]-x[1])))
 return list(dict.fromkeys(out))
def affine_primal(A,B,M,R):
 # Exact reduced-row-echelon parameterization of active equality slice.
 mat=[list(a)+[b]for a,b in zip(M,R)];pivot=[];k=0
 for j in range(3):
  i=next((i for i in range(k,len(mat))if mat[i][j]),None)
  if i is None:continue
  mat[i],mat[k]=mat[k],mat[i];v=mat[k][j];mat[k]=[x/v for x in mat[k]]
  for i in range(len(mat)):
   if i!=k:
    v=mat[i][j];mat[i]=[x-v*y for x,y in zip(mat[i],mat[k])]
  pivot.append(j);k+=1
  if k==len(mat):break
 if any(all(x==0 for x in r[:3])and r[3]!=0 for r in mat):return None
 free=[j for j in range(3)if j not in pivot];X=[F(0)]*3
 for i,j in enumerate(pivot):X[j]=mat[i][3]
 V=[]
 for f in free:
  v=[F(0)]*3;v[f]=F(1)
  for i,j in enumerate(pivot):v[j]=-mat[i][f]
  V.append(v)
 if len(free)==2:
  P=[(F(-20),F(-20)),(F(20),F(-20)),(F(20),F(20)),(F(-20),F(20))]
  for a,b in zip(A,B):
   P=clip_polygon(P,dot(a,V[0]),dot(a,V[1]),b-dot(a,X))
   if not P:return None
  z=P[0]
 elif len(free)==1:
  l,h=F(-20),F(20)
  for a,b in zip(A,B):
   p=dot(a,V[0]);q=b-dot(a,X)
   if p>0:h=min(h,q/p)
   elif p<0:l=max(l,q/p)
   elif q<0:return None
   if l>h:return None
  z=[l]
 elif len(free)==0:z=[]
 else:return None
 x=tuple(X[j]+sum(v[j]*w for v,w in zip(V,z))for j in range(3))
 if any(dot(a,x)>b for a,b in zip(A,B)):return None
 return x
def dual_exact(M,c):
 target=tuple(-v for v in c)
 if len(M)==1:
  a=M[0];j=next((j for j in range(3)if a[j]),None)
  if j is None:return None
  y=(target[j]/a[j],)
 elif len(M)==2:
  a,b=M;D=None
  for i,j in combinations(range(3),2):
   D=a[i]*b[j]-a[j]*b[i]
   if D:
    y=((target[i]*b[j]-target[j]*b[i])/D,(a[i]*target[j]-a[j]*target[i])/D);break
  if not D:return None
 else:y=solve(transpose(M),target)
 if y is None or min(y)<0 or tuple(sum(y[k]*M[k][j]for k in range(len(M)))for j in range(3))!=target:return None
 return y
def certify(A,B,c):
 a=np.array(A,dtype=float);b=np.array(B,dtype=float);cc=np.array(c,dtype=float)
 # Use float only for proposing a basis. Exact inequalities and dual identify optimum.
 opt=linprog(cc,A_ub=a,b_ub=b,bounds=[(None,None)]*3,method='highs',options={"dual_feasibility_tolerance":1e-9,"primal_feasibility_tolerance":1e-9})
 assert opt.success,opt.message
 slack=b-a@opt.x
 strong=list(np.flatnonzero(opt.ineqlin.marginals<-1e-8))
 tight=list(np.flatnonzero(abs(slack)<1e-7))
 ranked=list(dict.fromkeys(strong+tight+list(np.argsort(abs(slack))[:20])))
 # Handle exact degenerate objective support of rank 1 or 2 by rational affine slice.
 supports=[tuple(strong)] if 1<=len(strong)<=2 else []
 supports += [(i,)for i in ranked]+list(combinations(ranked,2))
 for ix in supports:
  M=[A[i]for i in ix];y=dual_exact(M,c)
  if y is None:continue
  x=affine_primal(A,B,M,[B[i]for i in ix])
  if x is None:continue
  f=dot(c,x);assert f==-dot(y,[B[i]for i in ix])
  return f,dict(basis=list(map(int,ix)),x=list(map(str,x)),dual=list(map(str,y)),objective=str(f))
 # active support plus enough other independent tight constraints to fill rank
 candidates=[]
 if len(strong)<=3:
  candidates.extend(tuple(sorted(strong+list(j)))for j in combinations([i for i in ranked if i not in strong],3-len(strong)))
 candidates.extend(combinations(ranked[:35],3))
 seen=set()
 for ix in candidates:
  if ix in seen:continue
  seen.add(ix)
  M=[A[i]for i in ix];x=solve(M,[B[i]for i in ix])
  if x is None:continue
  y=solve(transpose(M),[-v for v in c])
  if y is None or min(y)<0:continue
  if any(dot(row,x)>r for row,r in zip(A,B)):continue
  assert tuple(-sum(y[j]*M[j][i]for j in range(3))for i in range(3))==c
  f=dot(c,x);assert f==-dot(y,[B[i]for i in ix])
  return f,dict(basis=list(map(int,ix)),x=list(map(str,x)),dual=list(map(str,y)),objective=str(f))
 raise RuntimeError(('no exact optimal basis',opt.message,opt.x,strong,tight))
out=[]
for row in author:
 n=F(row['n']);u=row['U'];t=F(row['T'])
 for kind in ['baseline','old','new']:
  A,B,H=constraints(n,u,t,kind)
  obj=[(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1)),(F(u),F(0),F(1))]
  recorded=list(map(F,row[kind]));rec=[]
  for j,c in enumerate(obj):
   lo,lc=certify(A,B,c);minus,uc=certify(A,B,tuple(-x for x in c));hi=-minus
   a,b=recorded[2*j:2*j+2]
   assert a<=lo<=hi<=b,(n,u,t,kind,j,a,lo,hi,b)
   assert lo-a<=F(1,10**6) and b-hi<=F(1,10**6),(n,u,t,kind,j,a,lo,hi,b)
   rec.append({'index':j,'min':lc,'max_negative':uc,'recorded':[str(a),str(b)]})
  out.append(dict(n=str(n),U=u,T=str(t),kind=kind,certificates=rec));print('PASS',n,u,t,kind,flush=True)
Path(P/'lp_certificates.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS exact 3D rational primal and dual certificates',len(out)*8)
