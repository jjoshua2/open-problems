# All-sector and fixed N spin independent one-body spectral floor
import json,math
from fractions import Fraction as F
import numpy as np
DATA=json.loads("[{\"name\":\"SB-IMP_9\",\"U\":2,\"source\":\"eb7fc74c2f2517ebec02574e3d6b1d5ad278a437\",\"spins\":{\"dn\":[-1,[[0,0.36817684758965635,0],[-1.7066666666666674,0.26226161600560705,0],[-1.2800000000000007,0.322147960115311,0],[-0.8533333333333339,0.3499714745891532,0],[-0.426666666666667,0.3638803474354091,0],[0.42666666666666636,0.36388034743540887,0],[0.8533333333333324,0.3499714745891529,0],[1.2799999999999987,0.32214796011531094,0],[1.706666666666665,0.2622616160056077,0]]],\"up\":[-1,[[0,0.36817684758965635,0],[-1.7066666666666674,0.26226161600560705,0],[-1.2800000000000007,0.322147960115311,0],[-0.8533333333333339,0.3499714745891532,0],[-0.426666666666667,0.3638803474354091,0],[0.42666666666666636,0.36388034743540887,0],[0.8533333333333324,0.3499714745891529,0],[1.2799999999999987,0.32214796011531094,0],[1.706666666666665,0.2622616160056077,0]]]}},{\"name\":\"SB-DMFT-MT-HF_9\",\"U\":4,\"source\":\"c7e2de212ea6c45cf56ed47350037bd411453982\",\"spins\":{\"dn\":[-2,[[0,0.5004155168261739,0],[-4.135111111111112,0.1814151191629185,0],[-3.101333333333334,0.35331501137309473,0],[-2.0675555555555563,0.37607627120633635,0],[-1.0337777777777784,0.26456561736487005,0],[1.033777777777778,0.26456561736487016,0],[2.067555555555556,0.37607627120633624,0],[3.1013333333333337,0.3533150113730949,0],[4.135111111111112,0.18141511916291864,0]]],\"up\":[-2,[[0,0.5004155168261739,0],[-4.135111111111112,0.1814151191629185,0],[-3.101333333333334,0.35331501137309473,0],[-2.0675555555555563,0.37607627120633635,0],[-1.0337777777777784,0.26456561736487005,0],[1.033777777777778,0.26456561736487016,0],[2.067555555555556,0.37607627120633624,0],[3.1013333333333337,0.3533150113730949,0],[4.135111111111112,0.18141511916291864,0]]]}},{\"name\":\"SB-DMFT-MT-AHF_9\",\"U\":4,\"source\":\"5872399b3d63cd8bcf329699cf305317edde346b\",\"spins\":{\"dn\":[-0.8163280668802149,[[0,0.5379468184038297,0],[-3.0551851851851843,0.17161026873616173,0],[-2.0455555555555547,0.3321831900876031,0],[-1.0359259259259257,0.35044081055059606,0],[1.078,0.4100647830600035,0],[2.171777777777778,0.17739297162815634,0],[3.265555555555556,0.3000800710641833,0],[4.359333333333334,0.34276087804294236,0],[5.453111111111111,0.17199062032549148,0]]],\"up\":[-0.8163280668802149,[[0,0.5379468184038297,0],[-3.0551851851851843,0.17161026873616173,0],[-2.0455555555555547,0.3321831900876031,0],[-1.0359259259259257,0.35044081055059606,0],[1.078,0.4100647830600035,0],[2.171777777777778,0.17739297162815634,0],[3.265555555555556,0.3000800710641833,0],[4.359333333333334,0.34276087804294236,0],[5.453111111111111,0.17199062032549148,0]]]}},{\"name\":\"SB-DMFT-MI_9\",\"U\":8,\"source\":\"faf312225c778ba1fa077f9274d56aaa9f3dd2b2\",\"spins\":{\"dn\":[-4,[[-5.481050000003613,0.33811109822098767,0],[-4.263150000004288,0.4326249644180726,0],[-3.0452500000049625,0.39470056998354025,0],[-1.8273500000056373,0.18949069337701005,0],[-0.6094500000063121,0.04273778730070556,0],[0.6084499999930131,0.04273778730070556,0],[1.8263499999923383,0.1894906933770099,0],[3.0442499999916635,0.3947005699835403,0],[4.262149999990989,0.43262496441807236,0],[5.480049999990314,0.3381110982209877,0]]],\"up\":[-4,[[-5.481050000003613,0.33811109822098767,0],[-4.263150000004288,0.4326249644180726,0],[-3.0452500000049625,0.39470056998354025,0],[-1.8273500000056373,0.18949069337701005,0],[-0.6094500000063121,0.04273778730070556,0],[0.6084499999930131,0.04273778730070556,0],[1.8263499999923383,0.1894906933770099,0],[3.0442499999916635,0.3947005699835403,0],[4.262149999990989,0.43262496441807236,0],[5.480049999990314,0.3381110982209877,0]]]}}]")
N=[(5,5),(5,5),(4,4),(6,5)]
MU=[F(1),F(2),F(84817,100000),F(400004657,100000000)]
def H(q,s,mu):
 e,b=q["spins"][s]
 return F(e)+mu,[(F(p),F(v),F(w)) for p,v,w in b]
def inertia(A,b,t):
 # H-tI congruence diagonal bath plus scalar Schur complement.
 assert all(p!=t for p,v,w in b)
 sch=A-t-sum((v*v+w*w)/(p-t) for p,v,w in b)
 return sum(p<t for p,v,w in b)+(sch<0)
def bounds(A,b):
 # exact lower rank count, proposal via eigvalsh only; never rely on float.
 H=np.diag([float(A)]+[float(p) for p,v,w in b]).astype(complex)
 H[0,1:]=[complex(v,w) for p,v,w in b];H[1:,0]=H[0,1:].conj()
 out=[]
 for i,x in enumerate(np.linalg.eigvalsh(H)):
  t=F(math.floor(x*10**9)-2,10**9)
  while any(p==t for p,v,w in b) or inertia(A,b,t)>i:t-=F(1,10**9)
  u=F(math.ceil(x*10**9)+2,10**9)
  while any(p==u for p,v,w in b) or inertia(A,b,u)<i+1:u+=F(1,10**9)
  out.append((t,u))
 return out
def calc(q,mu,n):
 b=[bounds(*H(q,s,mu)) for s in ["up","dn"]];U=F(q["U"])
 c=min(F(0),-mu,U-2*mu)
 grand=c+sum(min(F(0),l) for B in b for l,u in B)
 fixed=c+sum(l for B,k in zip(b,n) for l,u in B[:k])
 return grand,fixed,b

# Selected correlated impurity/bath dimer splits; proposals rounded explicitly.
PARAM=[(0,F(1),F(0),F(226147,10**6)),(0,F(2),F(0),F(5004155,10**7)),(0,F(864622,10**6),F(0),F(537946,10**6)),(7,F(3948872,10**6),F(3044212,10**6),F(394698,10**6))]
def cluster(U,mu,beta,t):
 A=[[F(0) for j in range(16)] for i in range(16)]
 for state in range(16):
  n=[(state>>i)&1 for i in range(4)] # d_up,b_up,d_dn,b_dn
  A[state][state]=-mu*(n[0]+n[2])+beta*(n[1]+n[3])+U*n[0]*n[2]
  for i,j in [(0,1),(2,3)]:
   if n[i]!=n[j]:A[state][state^(1<<i)^(1<<j)]=t
 y=np.linalg.eigvalsh(np.array(A,dtype=float))[0]
 l=F(math.floor(y*10**9)-2,10**9)
 # Exact LDL positive pivots certify full local Fock spectrum >l.
 M=[r[:] for r in A]
 for i in range(16):M[i][i]-=l
 for i in range(16):
  p=M[i][i];assert p>0
  for j in range(i+1,16):
   for k in range(i+1,16):M[j][k]-=M[j][i]*M[i][k]/p
 return l
def split(q,n,p):
 j,mu,beta,t=p
 L=cluster(F(q["U"]),mu,beta,t)
 bb=[]
 for s in ["up","dn"]:
  A,b=H(q,s,mu);b=b[:]
  e,v,w=b[j];b[j]=(e-beta,v-t,w)
  bb.append(bounds(A,b))
 G=L+sum(min(F(0),l) for B in bb for l,u in B)
 E=L+sum(l for B,k in zip(bb,n) for l,u in B[:k])
 return G,E,L

# Exact trimer extension: rounded rational screen proposals.
TRI=[
 (0,4,F(997396,10**6),F(65459,10**6),F(-18498,10**6),F(260005,10**6),F(129853,10**6)),
 (0,3,F(2060434,10**6),F(0),F(-1572574,10**6),F(500415,10**6),F(313243,10**6)),
 (0,3,F(939608,10**6),F(700,10**6),F(-80063,10**6),F(537302,10**6),F(147777,10**6)),
 (2,7,F(3975653,10**6),F(-9867,10**6),F(3043869,10**6),F(119181,10**6),F(394210,10**6))
]
def car(x,k,create):
 if (x>>k&1)==int(create):return None
 return x^(1<<k), (-1)**(x&((1<<k)-1)).bit_count()
def cluster3(U,mu,bi,bj,ti,tj):
 A=[[F(0)for j in range(64)]for i in range(64)]
 for x in range(64):
  n=[x>>i&1 for i in range(6)]
  A[x][x]=-mu*(n[0]+n[3])+bi*(n[1]+n[4])+bj*(n[2]+n[5])+U*n[0]*n[3]
  for s in (0,3):
   for k,t in [(1,ti),(2,tj)]:
    for a,b in [(s,s+k),(s+k,s)]:
     u=car(x,b,False)
     if u is None:continue
     v=car(u[0],a,True)
     if v is None:continue
     A[v[0]][x]+=t*u[1]*v[1]
 assert A==list(map(list,zip(*A)))
 S={}
 for x in range(64):
  c=((x&7).bit_count(),(x>>3).bit_count())
  S.setdefault(c,[]).append(x)
 assert sum(map(len,S.values()))==64 and len(S)==16
 assert all(not A[x][y] for G in S.values() for x in G for y in range(64) if y not in G)
 # approximate proposal only for each block; exact positive rational LDL covers all.
 lower=[];pivmin=[]
 for G in S.values():
  M=[[A[i][j]for j in G]for i in G]
  y=np.linalg.eigvalsh(np.array(M,dtype=float))[0];l=F(math.floor(y*10**9)-2,10**9)
  for i in range(len(M)):M[i][i]-=l
  for i in range(len(M)):
   p=M[i][i]; assert p>0;pivmin.append(p)
   for j in range(i+1,len(M)):
    for k in range(i+1,len(M)):M[j][k]-=M[j][i]*M[i][k]/p
  lower.append(l)
 return min(lower),min(pivmin)
def split3(q,n,p):
 i,j,mu,bi,bj,ti,tj=p;assert i!=j and 0<=i<len(q["spins"]["up"][1]) and 0<=j<len(q["spins"]["up"][1])
 L,pivot=cluster3(F(q["U"]),mu,bi,bj,ti,tj)
 bb=[]
 for s in ["up","dn"]:
  A,b=H(q,s,mu);b=b[:]
  for z,beta,tau in [(i,bi,ti),(j,bj,tj)]:
   e,v,w=b[z];b[z]=(e-beta,v-tau,w)
  bb.append(bounds(A,b))
 G=L+sum(min(F(0),l)for B in bb for l,u in B)
 E=L+sum(l for B,k in zip(bb,n)for l,u in B[:k])
 return G,E,L,pivot

# Exact 3-bath extension; each p=(indices,mu,beta1,beta2,beta3,tau1,tau2,tau3).
TET=[
 ((0,4,5),F(1000034,10**6),F(12,10**6),F(-225361,10**6),F(225325,10**6),F(291170,10**6),F(233766,10**6),F(233744,10**6)),
 ((0,3,5),F(2054094,10**6),F(0),F(-1572541,10**6),F(0),F(500416,10**6),F(313243,10**6),F(12684,10**6)),
 ((0,3,4),F(858898,10**6),F(0),F(-547479,10**6),F(167086,10**6),F(537947,10**6),F(255223,10**6),F(196063,10**6)),
 ((2,7,4),F(3977599,10**6),F(-19335,10**6),F(3033585,10**6),F(-1599,10**6),F(119238,10**6),F(394212,10**6),F(27668,10**6))
]
def cluster4(U,mu,beta,tau):
 S={}
 for x in range(256):
  c=((x&15).bit_count(),(x>>4).bit_count());S.setdefault(c,[]).append(x)
 assert sum(map(len,S.values()))==256 and len(S)==25 and max(map(len,S.values()))==36
 lower=[];pivmin=[]
 for charge,G in S.items():
  idx={x:i for i,x in enumerate(G)}
  A=[[F(0)for _ in G]for _ in G]
  for x in G:
   ix=idx[x];n=[x>>i&1 for i in range(8)]
   A[ix][ix]=-mu*(n[0]+n[4])+sum(b*(n[k]+n[k+4])for k,b in enumerate(beta,1))+U*n[0]*n[4]
   for s in(0,4):
    for k,t in enumerate(tau,1):
     for a,b in [(s,s+k),(s+k,s)]:
      u=car(x,b,False)
      if u is None:continue
      v=car(u[0],a,True)
      if v is None:continue
      assert v[0] in idx
      A[idx[v[0]]][ix]+=t*u[1]*v[1]
  assert A==list(map(list,zip(*A)))
  y=np.linalg.eigvalsh(np.array(A,dtype=float))[0];l=F(math.floor(y*10**9)-2,10**9)
  for i in range(len(A)):A[i][i]-=l
  for i in range(len(A)):
   p=A[i][i];assert p>0;pivmin.append(p)
   for j in range(i+1,len(A)):
    for k in range(i+1,len(A)):A[j][k]-=A[j][i]*A[i][k]/p
  lower.append(l)
 return min(lower),min(pivmin)
def split4(q,n,p):
 I,mu,*x=p;beta=x[:3];tau=x[3:]
 assert len(set(I))==3 and all(0<=i<len(q["spins"]["up"][1])for i in I)
 L,pivot=cluster4(F(q["U"]),mu,beta,tau)
 bb=[]
 for s in ["up","dn"]:
  A,b=H(q,s,mu);b=b[:]
  for z,B,T in zip(I,beta,tau):
   e,v,w=b[z];b[z]=(e-B,v-T,w)
  bb.append(bounds(A,b))
 G=L+sum(min(F(0),l)for B in bb for l,u in B)
 E=L+sum(l for B,k in zip(bb,n)for l,u in B[:k])
 return G,E,L,pivot
for q,n,p,tri,tet in zip(DATA,N,PARAM,TRI,TET):
 C,D,_,_=split3(q,n,tri)
 G,E,T,piv=split4(q,n,tet)
 i,j,mu,bi,bj,ti,tj=tri;other=next(k for k in range(len(q["spins"]["up"][1]))if k not in(i,j))
 g0,e0,_,_=split4(q,n,((i,j,other),mu,bi,bj,F(0),ti,tj,F(0)))
 assert (g0,e0)==(C,D)
 assert G>C and E>D
 print(q["name"],"tet",str(tet[0]),list(map(str,tet[1:])),"local",str(T),"minpivot",float(piv),"grand",str(G),float(G),"fixed",str(E),float(E),"gain",float(G-C),"fixedgain",float(E-D),"zero extra PASS")
