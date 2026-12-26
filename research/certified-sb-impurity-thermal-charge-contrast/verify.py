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

from copy import deepcopy
P=json.loads("[{\"P0\":[[1,[1.970542,0.004609,-0.166902,0.253122,0.368177,0.237742,0.279612]],[-1,[0.293722,-0.084126,-0.249653,0.066014,0.134139,0.13655,0.129642]]],\"P1\":[[1,[0.016057,0,-0.25625,0.106951,0,0.094884,0.04517]],[-1,[1.997693,-0.000032,-0.185693,0.173581,0.368177,0.239417,0.238704]]],\"P2\":[[8,[1.041882,-0.007184,-0.282314,0.200508,0.368176,0.305876,0.255914]],[-1,[0.706326,0.081006,-0.057244,0.242302,0.134791,0.123938,0.13517]]],\"N\":[[1,[0.36609,-0.121204,-0.35892,0.069752,0.20002,0.199765,0.176292]],[-1,[1.628191,0.125427,-0.074286,0.362854,0.202145,0.180819,0.203102]]]},{\"P0\":[[4,[6.053714,-0.001126,-1.572551,0.000001,0.500416,0.313241,0.016265]],[-1,[1.027385,-0.001635,-1.660671,0.000081,0.500416,0.319434,0.080872]]],\"P1\":[[1,[1.037086,-0.01028,-1.667692,0.000243,0.500415,0.313409,0.077032]],[-4,[6.046516,-0.051316,-1.114993,0.928944,0.500416,0.265661,0.261512]]],\"P2\":[[16,[2.050989,-0.000004,-1.572463,0,0.500416,0.31324,0.019148]],[-1,[2.054094,0,-1.57256,0,0.500415,0.313244,0.012689]]],\"N\":[[8,[-0.876505,-0.009033,0.001099,0.060798,0.078057,0.041384,0.017518]],[-4,[5.067865,0.683291,-1.390624,0.548152,0.474944,0.376075,0.145488]]]},{\"P0\":[[2,[2.858632,0.000232,-0.547474,0.167084,0.537947,0.255223,0.196063]],[-1,[-0.141102,0,-0.547473,0.167096,0.537947,0.255221,0.196063]]],\"P1\":[[1,[-0.141102,0,-0.547475,0.167099,0.537947,0.255221,0.196062]],[-2,[2.858586,0.000272,-0.547477,0.167082,0.537947,0.255223,0.196063]]],\"P2\":[[16,[0.858898,0,-0.547476,0.167087,0.537947,0.255223,0.196063]],[-2,[0.858898,0,-0.547483,0.167081,0.537947,0.255222,0.196063]]],\"N\":[[8,[-3.346504,-1.040383,-1.902099,0.053076,0.328218,0.224786,0.410065]],[-4,[4.856386,0.002191,-0.547545,0.167081,0.537947,0.255224,0.196063]]]},{\"P0\":[[1,[5.037419,-0.013559,2.972466,-0.001601,0.139066,0.393756,0.013256]],[-4,[0.007151,-0.467767,3.003006,-0.208003,0.117194,0.394211,0.01794]]],\"P1\":[[2,[1.953604,-0.066714,3.057391,-0.001599,0.149522,0.393525,0.023356]],[-1,[4.936075,-0.041054,3.037027,-0.001582,0.235261,0.391427,0.022542]]],\"P2\":[[16,[4.021324,-0.059743,2.980495,-0.001568,0.320683,0.392112,0.013975]],[-4,[3.668796,-0.004216,3.312844,-0.027551,0.031025,0.394595,0.019426]]],\"N\":[[4,[0.01327,-0.424959,3.00051,-0.202613,0.115858,0.394206,0.018381]],[-1,[5.02078,-0.016995,2.986771,-0.0016,0.146979,0.393622,0.011747]]]}]")
U0=list(map(F,['-10.478492856','-23.25915328','-13.83079879','-34.580478552']))

# directed fixed point exp for nonpositive arguments, use rational range reduction.
S=10**40
def ceil(x):return -(-x.numerator//x.denominator)
def down(x):return x.numerator//x.denominator
from functools import lru_cache
@lru_cache(maxsize=200000)
def exp_bounds(x):
 assert x<=0
 y=-x;k=0
 while y>F(1,2):y/=2;k+=1
 a=b=S;tl=th=S
 for n in range(1,65):
  tl=down(F(tl)*y/n);th=ceil(F(th)*y/n);a+=tl;b+=th
 b+=ceil(F(th)*y/65/(1-y/66))
 for j in range(k):a=a*a//S;b=ceil(F(b*b,S))
 return F(S*S//b,S),F(ceil(F(S*S,a)),S)
def log_bounds(x):
 assert x>=1
 k=0
 while x>=2:x/=2;k+=1
 def small(q):
  z=(q-1)/(q+1);t=z;s=F(0)
  for j in range(48):s+=t/(2*j+1);t*=z*z
  return 2*s,2*(s+t/(97*(1-z*z)))
 a,b=small(x);c,d=small(F(2));return a+k*c,b+k*d
def logZ(E,T):
 m=min(E);Zl=Zu=F(0)
 for e in E:
  l,u=exp_bounds(-(e-m)/T);Zl+=l;Zu+=u
 # rational log inputs can be rounded down/up on fixed scale; avoid huge denominators.
 zl=F(down(S*Zl),S);zu=F(ceil(S*Zu),S)
 return m,log_bounds(zl)[0],log_bounds(zu)[1]
from itertools import combinations,product
def spectrum(e,k):return [sum(x) for x in combinations(e,k)]
def freeF(e,k,T,upper):
 m,l,h=logZ(spectrum(e,k),T)
 return m-T*(l if upper else h)
def diag_levels(q,n):
 E=[]
 for a,b in product(range(2),repeat=2):
  ee=F(q['spins']['up'][0])*a+F(q['spins']['dn'][0])*b+F(q['U'])*a*b
  eu=[F(x[0]) for x in q['spins']['up'][1]];ed=[F(x[0]) for x in q['spins']['dn'][1]]
  E.append([ee+x+y for x in spectrum(eu,n[0]-a) for y in spectrum(ed,n[1]-b)])
 return E
# avoid enumerate full cross product for diag at each T: separately get product partition with common energy shift
def diagF(q,n,T):
 z=[]
 for a,b in product(range(2),repeat=2):
  ee=F(q['spins']['up'][0])*a+F(q['spins']['dn'][0])*b+F(q['U'])*a*b
  eu=[F(x[0]) for x in q['spins']['up'][1]];ed=[F(x[0]) for x in q['spins']['dn'][1]]
  z.append((ee,eu,ed,a,b))
 # get separate spin partition each, lower/upper fixed point exp around own minimum
 gg=[]
 for ee,eu,ed,a,b in z:
  seq=[spectrum(eu,n[0]-a),spectrum(ed,n[1]-b)]
  m=ee;lo=hi=F(1)
  for E in seq:
   mm=min(E);m+=mm;L=H=F(0)
   for e in E:
    l,h=exp_bounds(-(e-mm)/T);L+=l;H+=h
   lo*=F(down(S*L),S);hi*=F(ceil(S*H),S)
  gg.append((m,lo,hi))
 m=min(r[0] for r in gg);weights=[]
 for e,l,h in gg:
  a,b=exp_bounds(-(e-m)/T);weights.append((F(down(S*l*a),S),F(ceil(S*h*b),S)))
 Zl=sum(x[0] for x in weights);Zh=sum(x[1] for x in weights)
 assert Zl>=1
 return m-T*log_bounds(Zl)[0],weights,Zl,Zh
def fixed(x):return str(F(down(x*10**12),10**12)),str(F(ceil(x*10**12),10**12))
Ts=list(map(F,['.01','.025','.05','.1','.2','.5','1','2','4','8','16']))
PRIOR=json.loads("{\"SB-IMP_9 P0 1\":\"-5276464047/500000000\",\"SB-IMP_9 P0 -1\":\"-5409789469/500000000\",\"SB-IMP_9 P1 1\":\"-2478603893/250000000\",\"SB-IMP_9 P1 -1\":\"-11447645461/1000000000\",\"SB-IMP_9 P2 8\":\"-5215085757/500000000\",\"SB-IMP_9 P2 -1\":\"-5409787841/500000000\",\"SB-IMP_9 N 1\":\"-1956764433/200000000\",\"SB-IMP_9 N -1\":\"-589193497/50000000\",\"SB-DMFT-MT-HF_9 P0 4\":\"-2329274603/100000000\",\"SB-DMFT-MT-HF_9 P0 -1\":\"-11757252893/500000000\",\"SB-DMFT-MT-HF_9 P1 1\":\"-5652953459/250000000\",\"SB-DMFT-MT-HF_9 P1 -4\":\"-6775048423/250000000\",\"SB-DMFT-MT-HF_9 P2 16\":\"-928957343/40000000\",\"SB-DMFT-MT-HF_9 P2 -1\":\"-2353410849/100000000\",\"SB-DMFT-MT-HF_9 N 8\":\"-20855443373/1000000000\",\"SB-DMFT-MT-HF_9 N -4\":\"-7284645019/250000000\",\"SB-DMFT-MT-AHF_9 P0 2\":\"-13697075229/1000000000\",\"SB-DMFT-MT-AHF_9 P0 -1\":\"-1429058943/100000000\",\"SB-DMFT-MT-AHF_9 P1 1\":\"-13317968943/1000000000\",\"SB-DMFT-MT-AHF_9 P1 -2\":\"-1953768907/125000000\",\"SB-DMFT-MT-AHF_9 P2 16\":\"-13824873109/1000000000\",\"SB-DMFT-MT-AHF_9 P2 -2\":\"-14081492101/1000000000\",\"SB-DMFT-MT-AHF_9 N 8\":\"-3108031161/250000000\",\"SB-DMFT-MT-AHF_9 N -4\":\"-4671071847/250000000\",\"SB-DMFT-MI_9 P0 1\":\"-34669024891/1000000000\",\"SB-DMFT-MI_9 P0 -4\":\"-6941344273/200000000\",\"SB-DMFT-MI_9 P1 2\":\"-8171228189/250000000\",\"SB-DMFT-MI_9 P1 -1\":\"-35661906811/1000000000\",\"SB-DMFT-MI_9 P2 16\":\"-6930594273/200000000\",\"SB-DMFT-MI_9 P2 -4\":\"-346982469/10000000\",\"SB-DMFT-MI_9 N 4\":\"-15352416849/500000000\",\"SB-DMFT-MI_9 N -1\":\"-17835205939/500000000\"}")
OUT=[]
for q,n,tet,u,pr in zip(DATA,N,TET,U0,P):
 I=tet[0];shifts=[]
 for kind,pairs in pr.items():
  for g,x in pairs:
   g=F(g);p=tuple(F(str(t))for t in x);r=deepcopy(q);const=F(0)
   de=g if kind in ('N','P1')else -g if kind=='P0'else F(0)
   dU=-2*g if kind=='P1'else F(0) if kind=='N'else g
   if kind=='P0':const=g
   r['U']=F(r['U'])+dU
   for key in r['spins']:r['spins'][key][0]=F(r['spins'][key][0])+de
   mu=p[0];beta=p[1:4];tau=p[4:];L,_=cluster4(F(r['U']),mu,beta,tau);bb=[]
   for s in ['up','dn']:
    aa,b=H(r,s,mu);b=b[:]
    for z,B,T in zip(I,beta,tau):
     e,v,w=b[z];b[z]=(e-B,v-T,w)
    bb.append([l for l,h in bounds(aa,b)])
   assert L+const+sum(sum(B[:k]) for B,k in zip(bb,n))==F(PRIOR[q['name']+' '+kind+' '+str(g)])
   shifts.append((kind,g,L+const,bb))
 dim=math.comb(len(q['spins']['up'][1])+1,n[0])*math.comb(len(q['spins']['dn'][1])+1,n[1])
 ld=log_bounds(F(dim))[1]
 V2=sum(F(x[1])**2+F(x[2])**2 for x in q['spins']['up'][1])
 assert q['spins']['up']==q['spins']['dn']
 h=math.isqrt(down(V2*10**24))+1;V=F(h,10**12);assert V*V>=V2
 for T in Ts:
  Ud,w,Zl,Zh=diagF(q,n,T);up=min(u,Ud)
  rows={k:[F(0),F(2 if k=='N'else 1)] for k in pr};base=deepcopy(rows)
  for kind,g,L,bb in shifts:
   E=L+sum(sum(B[:k]) for B,k in zip(bb,n))
   Lh=L+sum(freeF(B,k,T,False) for B,k in zip(bb,n))
   L0=E-T*ld;assert Lh>=L0-F(1,10**20)
   for target,v in [(rows,(max(Lh,L0)-up)/g),(base,(L0-up)/g)]:
    if g>0:target[kind][0]=max(F(0),v)
    else:target[kind][1]=min(F(2 if kind=='N'else 1),v)
  # high-T reverse relative entropy + Pinsker: |P-Pdiag| <= sqrt(sumV²)/T.
  D=V/T
  qlo=(w[1][0]+w[2][0])/Zh;qhi=(w[1][1]+w[2][1])/Zl
  pin=[max(F(0),qlo-D),min(F(1),qhi+D)]
  pre=rows['P1'][:];rows['P1']=[max(pre[0],pin[0]),min(pre[1],pin[1])]
  assert all(l<=h for l,h in rows.values())
  OUT.append(dict(name=q['name'],T=str(T),upper=fixed(up)[1],base={k:[fixed(l)[0],fixed(h)[1]]for k,(l,h)in base.items()},shift={k:[fixed(l)[0],fixed(h)[1]]for k,(l,h)in rows.items()},P1_shift=[fixed(pre[0])[0],fixed(pre[1])[1]],P1_pin=[fixed(pin[0])[0],fixed(pin[1])[1]],P1_diag=[fixed(qlo)[0],fixed(qhi)[1]],Sz_pin=[fixed(max(F(-1,2),(w[2][0]/Zh-w[1][1]/Zl)/2-D))[0],fixed(min(F(1,2),(w[2][1]/Zl-w[1][0]/Zh)/2+D))[1]]))
 print(q['name'],'PASS',flush=True)
print('RESULT_JSON',json.dumps(OUT))
