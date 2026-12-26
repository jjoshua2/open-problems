import sys,json
from fractions import Fraction as F
from mpmath import iv
from functools import lru_cache
iv.dps=85
def v(x):x=F(x);return iv.mpf(x.numerator)/x.denominator
def vec(A,x):return [sum(a*b for a,b in zip(r,x)) for r in A]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mat(A,B):return [[dot(r,c) for c in zip(*B)] for r in A]
def params(q,R):
 a,b,c,d,e=q;return [[a+b+e,-e],[-e,c+d+e]],[b*R,d*R],(b+d)*R*R
@lru_cache(None)
def coul(alpha,d2):
 t=alpha*d2;assert 0<=t<40
 # positive expansion exp(-t)*sum t^n/n! int_0^1(1-u^2)^n du
 term=iv.mpf(1);s=term
 for j in range(1,201):
  term*=v(2*t/F(2*j+1));s+=term
 ratio=v(2*t/F(403));assert ratio<1
 tail=term*ratio/(1-ratio)
 b=iv.exp(-v(t)) * (s+iv.mpf([0,tail.b]))
 return 2*iv.sqrt(v(alpha)/iv.pi)*b
def elem(p,q,R,Z):
 A,L,C=params(p,R);B,K,D=params(q,R)
 M=[[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
 det=M[0][0]*M[1][1]-M[0][1]**2
 assert det>0 and M[0][0]>0
 for X in [A,B]:assert X[0][0]>0 and X[0][0]*X[1][1]-X[0][1]**2>0
 Q=[[M[1][1]/det,-M[0][1]/det],[-M[1][0]/det,M[0][0]/det]]
 w=[i+j for i,j in zip(L,K)];mu=vec(Q,w)
 overlap=iv.exp(v(dot(w,mu)-C-D))/iv.sqrt(v(det**3))
 tail=[i-j for i,j in zip(vec(B,mu),K)]
 # Laplacian on ket alone (not gradient product)
 kinetic=3*(B[0][0]+B[1][1])-3*sum(mat(mat(B,B),Q)[i][i] for i in range(2))-2*dot(tail,tail)
 e=v(kinetic+F(Z[0]*Z[1],R))
 for i in range(2):
  for j,z in enumerate(Z):e-=z*coul(1/Q[i][i],(mu[i]-j*R)**2)
 e+=coul(1/(Q[0][0]+Q[1][1]-2*Q[0][1]),(mu[0]-mu[1])**2)
 return overlap,overlap*e
d=json.loads(sys.argv[1]);rows=json.loads(d['rows.json'])
for H,row in zip(['H2','HeH'],rows):
 p=json.loads(d[H+'_proposal.json'],parse_float=F);R=F(p['R']);Z=(p['ZA'],p['ZB']);B=[list(map(F,q)) for q in p['basis']];c=list(map(F,p['c']));assert len(B)==len(c)==24
 assert (R,Z)==((F(7,5),(1,1)) if H=='H2' else (F(1829,1250),(2,1)))
 N=E=iv.mpf(0)
 for i in range(24):
  for j in range(24):
   s,h=elem(B[i],B[j],R,Z);w=v(c[i]*c[j]);N+=w*s;E+=w*h
 assert N>0
 ray=E/N;U=F(row['U']);assert ray<v(U) and ray>v(U-F(1,10**12))
 print(H,'independent ordered576 Laplacian/positive Boys',ray,'norm',N,flush=True)
