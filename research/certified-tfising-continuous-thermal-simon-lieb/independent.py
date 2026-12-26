import numpy as np,json,base64,zlib
from fractions import Fraction as F
from itertools import product
from math import factorial,comb,ceil
def trace(h,M):
 # Root down representatives, explicit column permutations, reversed order of 8 other sites.
 points=list(reversed(list(product(range(3),repeat=2))));root=points.index((1,1));others=[i for i in reversed(range(9))if i!=root]
 q=h.denominator;hn=h.numerator
 edges=[(i,j)for i in range(9)for j in range(i)if sum(abs(points[i][k]-points[j][k])for k in range(2))==1]
 assert len(edges)==12
 d=256;Z=np.array([[-1 if i==root else 1-2*(m>>others.index(i)&1)for i in range(9)]for m in range(d)],dtype=object)
 diag=np.array([q*sum(z[i]*z[j]for i,j in edges)for z in Z],dtype=object)
 Dg=np.array([4-sum(i in e for e in edges)for i in range(9)],dtype=object)
 W=Z@Dg;C=Z.sum(axis=1)
 # right action by A±, with root down representative; root flip maps all other bits complemented and parity sign.
 ix=np.arange(d)
 def right(A,sign):
  R=A*diag[None,:]
  for b in range(8):R+=hn*A[:,ix^(1<<b)]
  R+=sign*hn*A[:,ix^255]
  return R
 # Opposite mixed block recurrence derivative D_{k}=D_{k-1} A_+ + A_-^{k-1} W,
 # trace root is -I since representative root down.
 P=np.eye(d,dtype=object);N=P.copy();X=np.zeros((d,d),dtype=object);Y=X.copy()
 z=[F(1)];w=[F(0)];c=[F(0)]
 for k in range(1,M+1):
  X=right(X,1)+N*W[None,:];Y=right(Y,1)+N*C[None,:]
  P=right(P,1);N=right(N,-1)
  f=F(1,512*q**k*factorial(k))
  z.append(f*int(np.trace(P)+np.trace(N)))
  w.append(-2*q*f*int(np.trace(X)))
  c.append(-2*q*f*int(np.trace(Y)))
 return z,w,c
def dec(s):return json.loads(zlib.decompress(base64.b64decode(s)))
def horner(c,b):
 y=F()
 for x in reversed(c):y=y*b+x
 return y
def rem(h,M,b):
 v=b*(12+9*h);eb=F(3)**ceil(v)
 return eb*v**(M+1)/factorial(M+1),12*b*eb*v**M/factorial(M)
def bern0(p,b):
 # direct closed formula on [0,b], all archived leaf covers are single leaf.
 M=len(p)-1
 w=[p[k]*b**k for k in range(M+1)]
 return [sum(w[k]*F(comb(i,k),comb(M,k))for k in range(i+1))for i in range(M+1)]
def interval(Z,Q,b,Rz,Rq):
 z=horner(Z,b);q=horner(Q,b);assert z>Rz
 return min((q-Rq)/(z-Rz),(q-Rq)/(z+Rz)),max((q+Rq)/(z-Rz),(q+Rq)/(z+Rz))
def up(x,s=10**12):return F(-(-x.numerator*s//x.denominator),s)
def main(rows,tr,comp,anchors):
 h=F(rows['h']);M=rows['M'];assert M==104
 Z,Q,C=trace(h,M)
 assert [list(map(str,k))for k in (Z,Q,C)]==[rows[k]for k in ('Z','Q','C')]
 print('all 105 exact coefficients, 3 traces match')
 rz,rq=rem(h,M,F(rows['beta_max']));assert (rz,rq)==(F(rows['Rz']),F(rows['Rq']))
 for p in rows['points']:
  b=1/F(p['T']);q=interval(Z,Q,b,rz,rq);l=interval(Z,C,b,rz,rq);assert q==tuple(map(F,p['q']))and l==tuple(map(F,p['ell']))
  assert up(l[1]/(1-q[1]))==F(p['chiU'])
 for p in tr['extra_points']:
  b=1/F(p['T']);r,s=rem(h,M,b);assert (r,s)==(F(p['Rz']),F(p['Rq']))
  assert interval(Z,Q,b,r,s)==tuple(map(F,p['q']))
  if p['T']=='93/50':assert F(p['q'][0])>1
 print('all point intervals and 1.86 strict nonwin PASS')
 for a,extra in [(rows['covers'],False),(tr['extra_covers'],True)]:
  for p in a:
   b=1/F(p['Tmin']);r,s=rem(h,M,b)if extra else (rz,rq)
   cap=F(p['qU']);v=[cap*z-q for z,q in zip(Z,Q)];v[0]-=cap*r+s
   assert len(p['leaves'])==1 and F(p['leaves'][0]['a'])==0 and F(p['leaves'][0]['b'])==b
   m=min(bern0(v,b));assert m>0 and m==F(p['leaves'][0]['min'])
 print('all 10 continuous Bernstein covers exact')
 for p in tr['finite_caps']:
  L=p['L'];q=F(p['qU']);ell=F(p['ellU']);r=next(r for r in rows['points']if r['T']==p['T'])
  assert q==up(F(r['q'][1]))and ell==up(F(r['ell'][1]))
  cap=sum(q**(max(min(a,L-a),min(b,L-b))//2)for a,b in product(range(L),repeat=2))/L**2
  assert up(cap)==F(p['m2U'])and up(ell/(1-q))==F(p['chiU'])
 print('14 finite caps exact')
if __name__=='__main__':
 import sys
 main(dec(open(sys.argv[1]).read()),dec(open(sys.argv[2]).read()),dec(open(sys.argv[3]).read()),json.load(open(sys.argv[4])))
