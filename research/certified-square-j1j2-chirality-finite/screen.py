import numpy as np,itertools as it, json,sys,hashlib
from fractions import Fraction as F
from scipy.linalg import eigh
from math import lcm
from collections import Counter
W=[w for w in range(512) if w.bit_count()==4];p={w:i for i,w in enumerate(W)};n=len(W);I=np.eye(n,dtype=np.int64)
def P(i,j):
 A=np.zeros((n,n),np.int64)
 for k,w in enumerate(W):
  v=w^((1<<i)|(1<<j)) if (w>>i^w>>j)&1 else w;A[p[v],k]=1
 return A
def J(a,b,c):return P(a,b)@P(b,c)-P(b,c)@P(a,b) # physical 4chi=iJ
groups=[[],[],[],[]]
for i,j in it.combinations(range(9),2):
 x,y=divmod(i,3);a,b=divmod(j,3)
 if abs(x-a)+abs(y-b)==1:groups[0 if (x==a and x!=1)or(y==b and y!=1)else 1].append((i,j))
 elif abs(x-a)==abs(y-b)==1:groups[2 if 4 in (i,j)else 3].append((i,j))
assert list(map(len,groups))==[8,4,4,4]
M=[sum(2*P(i,j)-I for i,j in g)for g in groups] # K=4S.S
kinds=['uniform','difference','diag','uniform_stag','diff_stag','uniform_stripe']
C={k:np.zeros_like(I) for k in kinds}
for x,y in it.product(range(2),repeat=2):
 a,b,c,d=3*x+y,3*(x+1)+y,3*x+y+1,3*(x+1)+y+1
 T=[J(a,b,d),J(a,d,c),J(a,b,c),J(b,d,c)]
 corners=[(x,y),(x+1,y),(x,y+1),(x+1,y+1)]
 for i,j,k in [(0,1,3),(0,3,2),(0,1,2),(1,3,2)]:
  a0,b0,c0=corners[i],corners[j],corners[k]
  assert (b0[0]-a0[0])*(c0[1]-a0[1])-(b0[1]-a0[1])*(c0[0]-a0[0])==1
 C['uniform']+=sum(T);C['difference']+=T[0]+T[1]-T[2]-T[3];C['diag']+=2*(T[0]+T[1]);C['uniform_stag']+=(-1)**(x+y)*sum(T);C['diff_stag']+=(-1)**(x+y)*(T[0]+T[1]-T[2]-T[3]);C['uniform_stripe']+=(-1)**x*sum(T)
Q={k:-v@v for k,v in C.items()} # Q/4096=(patch avg physical chirality)^2
assert all(np.array_equal(v,-v.T) for v in C.values())
def check_pd(A):
 A=A.tolist();prev=1
 for i in range(n):
  a=A[i][i];assert a>0
  for j in range(i+1,n):
   for k in range(j,n):
    z,r=divmod(A[j][k]*a-A[j][i]*A[i][k],prev);assert r==0;A[j][k]=A[k][j]=z
  prev=a
 return prev.bit_length()
def verify_geom():
 # counts for each actual torus translate and sign modulation
 for k in kinds:
  sg=lambda x,y: (-1)**(x+y) if k in ('uniform_stag','diff_stag') else (-1)**x if k=='uniform_stripe' else 1
  count=Counter()
  for x,y in it.product(range(8),repeat=2):
   for u,v in it.product(range(2),repeat=2):
    a,b=(x+u)%8,(y+v)%8;count[a,b]+=sg(x,y)*sg(u,v)
  assert count=={(a,b):4*sg(a,b)for a,b in it.product(range(8),repeat=2)}
 for j in [F(1,2),F(13,25),F(11,20),F(3,5)]:
  for u,v in [(F(0),F(0)),(F(1),2*j),(F(1,3),j)]:
   ws=[u,2-2*u,v,2*j-v]
   E=Counter()
   for x,y in it.product(range(8),repeat=2):
    for w,g in zip(ws,groups):
     for a,b in g:
      E[frozenset(((a//3+x)%8,(a%3+y)%8)for a in (a,b))]+=w
   assert len(E)==256
   for e,w in E.items():
    (a,b),(c,d)=e;dx=min((a-c)%8,(c-a)%8);dy=min((b-d)%8,(d-b)%8)
    assert w==4*(1 if dx+dy==1 else j)
verify_geom()
# independent source and exact upper premises
inp=json.loads(sys.stdin.read());src=inp['src'];d=inp['upper'];us={F(r['instance'].split('_')[-1]):F(r['U']) for r in d['rows'] if r['instance'].split('_')[-1] in ['0.5','0.52','0.55']}
ue=F(d['NN'])+F(3,5)*F(d['NNN']);us[F(3,5)]=F(-468234878935,10**12);assert ue<=us[F(3,5)]
for z,j in zip(src,us):
 a=json.loads(z['raw'],parse_float=F);assert a['instance_id']==f'J1J2/square_64_P_{float(j)}' and a['n_sites']==64 and a['boundary']=='P' and a['params']=={'J2':j}
# Full 8-state identity chirality sign from Pauli; S=Pauli/2, i(PabPbc-PbcPab)=4chi (ordering basis).
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);P3=lambda a,b:np.array([[int(v==(w^((1<<a)|(1<<b)) if ((w>>a)^(w>>b))&1 else w))for w in range(8)]for v in range(8)])
chi=sum((1 if ((a-b)*(b-c)*(a-c))<0 else -1)*np.kron(np.kron([X,Y,Z][c],[X,Y,Z][b]),[X,Y,Z][a])for a,b,c in it.permutations(range(3)))/8
assert np.array_equal(4*chi,1j*(P3(0,1)@P3(1,2)-P3(1,2)@P3(0,1)))
# freeze rational witnesses from bounded numerical proposals, no floating arithmetic inside proof replay
out=[]
for k in kinds:
 Cq=Q[k];g=F(int(np.ceil(eigh(Cq/4096,subset_by_index=[n-1,n-1],eigvals_only=True)[0]*10**6))+1,10**6) if 'witness' not in inp else F(inp['witness'][k]['geo'])
 den=lcm(g.denominator,4096);bt=check_pd(int(den*g)*I.astype(object)-int(den/4096)*Cq.astype(object))
 out.append(dict(channel=k,geometry=str(g),bits=bt))
 for j,U in us.items():
  if 'witness' in inp:
   w=inp['witness'][k][str(j)];u,v,lam,c=map(F,[w['u'],w['v'],w['lam'],w['c']])
  else:
   from scipy.optimize import differential_evolution
   def fun(x):
    u,v,lam=x;ws=[u,2-2*u,v,2*float(j)-v]
    h=sum(a*b for a,b in zip(ws,M))/16
    c=eigh(h-lam*Cq/4096,subset_by_index=[0,0],eigvals_only=True)[0]
    return (float(U)-c)/lam
   r=differential_evolution(fun,[(0,1),(0,2*float(j)),(.1,100)],popsize=6,maxiter=20,tol=1e-5,seed=3)
   u=F(round(r.x[0]*10000),10000);v=min(2*j,F(round(r.x[1]*10000),10000));lam=F(round(r.x[2]*10000),10000)
   h=sum(float(a)*b for a,b in zip([u,2-2*u,v,2*j-v],M))/16
   zz=eigh(h-float(lam)*Cq/4096,subset_by_index=[0,0],eigvals_only=True)[0]
   c=F(int(np.floor(zz*10**7))-1,10**7)
  ww=[u,2-2*u,v,2*j-v];assert all(v>=0 for v in ww) and lam>0
  den=lcm(*[v.denominator for v in [*(a/16 for a in ww),lam/4096,c]])
  X=sum(int(den*a/16)*b.astype(object)for a,b in zip(ww,M))-int(den*lam/4096)*Cq.astype(object)-int(den*c)*I.astype(object)
  bt=check_pd(X);val=(U-c)/lam
  out.append(dict(channel=k,j=str(j),u=str(u),v=str(v),lam=str(lam),c=str(c),U=str(U),cap=str(val),decimal=float(val),geometry=str(g),bits=bt,strict=val<g))
 print('PASS',k,flush=True)
print(json.dumps(out))
