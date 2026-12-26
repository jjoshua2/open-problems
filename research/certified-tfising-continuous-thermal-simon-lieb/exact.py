from fractions import Fraction as F
from itertools import product
from math import factorial,ceil,comb
import numpy as np,json
pts=list(product(range(3),range(3)));n=9;root=4;iothers=[i for i in range(n)if i!=root];d=1<<(n-1)
E=[(i,j)for i in range(n)for j in range(i+1,n)if sum(abs(pts[i][a]-pts[j][a])for a in (0,1))==1];assert len(E)==12
z=np.ones((d,n),dtype=object)
for b,i in enumerate(iothers):z[:,i]=[1-2*(x>>b&1)for x in range(d)]
deg=[4-sum(i in e for e in E)for i in range(n)];assert sum(deg)==12 and deg[root]==0
W=z@np.array(deg,dtype=object);L=z.sum(1)
f1=[np.array([i^(1<<b)for i in range(d)])for b in range(n-1)];f2=np.arange(d)^ (d-1)
def trace_coeff(h,bmax):
 q=h.denominator;hn=h.numerator;diag=q*sum(z[:,i]*z[:,j]for i,j in E)
 def left(A,sgn):
  out=diag[:,None]*A
  for idx in f1:out+=hn*A[idx,:]
  out+=sgn*hn*A[f2,:];return out
 B=F(len(E))+n*h;v=bmax*B;eb=F(3)**ceil(v);M=1
 while True:
  Rz=eb*v**(M+1)/factorial(M+1);Rq=12*bmax*eb*v**M/factorial(M)
  if max(Rz,Rq)<F(1,10**18):break
  M+=1
 # coefficients scaled by beta/q; cross block derivative of Aint + lambda W.
 P=np.eye(d,dtype=object);N=P.copy();D=np.zeros((d,d),dtype=object);G=D.copy()
 Z=[F(1)];Q=[F(0)];C=[F(0)]
 for k in range(1,M+1):
  D=left(D,-1)+W[:,None]*P;G=left(G,-1)+L[:,None]*P
  P=left(P,1);N=left(N,-1)
  Z.append(F(int(sum(np.diag(P))+sum(np.diag(N))),2*d*q**k*factorial(k)))
  Q.append(F(q*int(sum(np.diag(D))),d*q**k*factorial(k)))
  C.append(F(q*int(sum(np.diag(G))),d*q**k*factorial(k)))
  if k%20==0:print('degree',k,'/',M,flush=True)
 return Z,Q,C,Rz,Rq,M
def evalpoly(p,x):
 y=F(0)
 for a in reversed(p):y=y*x+a
 return y
def interval(Z,Q,Rz,Rq,b):
 z=evalpoly(Z,b);q=evalpoly(Q,b);assert z>Rz
 u=[a/c for a in(q-Rq,q+Rq)for c in(z-Rz,z+Rz)]
 return min(u),max(u)
def bernstein(p,a,b):
 M=len(p)-1
 # p(a+(b-a)t) using exact Horner composition, then power->Bernstein
 c=[p[-1]]
 for cn in reversed(p[:-1]):
  out=[F(0)]*(len(c)+1)
  for i,v in enumerate(c):out[i]+=a*v;out[i+1]+=(b-a)*v
  out[0]+=cn;c=out
 assert len(c)==M+1
 return [sum(c[k]*F(comb(i,k),comb(M,k))for k in range(i+1))for i in range(M+1)]
def certify(Z,Q,Rz,Rq,b0,b1,num,den=1000):
 cap=F(num,den)
 p=[cap*z-q for z,q in zip(Z,Q)];p[0]-=cap*Rz+Rq
 leaves=[]
 def rec(a,b,depth):
  v=bernstein(p,a,b)
  if min(v)>0:
   leaves.append({'a':str(a),'b':str(b),'min':str(min(v))});return
  if depth>=8:raise ValueError(('nonwin',str(a),str(b),float(min(v))))
  c=(a+b)/2;rec(a,c,depth+1);rec(c,b,depth+1)
 rec(b0,b1,0);return leaves
def outward(x,k=10**12):
 return F(-(-x.numerator*k//x.denominator),k)
if __name__=='__main__':
 h=F('3.04438');bmax=F(10,19)
 Z,Q,C,Rz,Rq,M=trace_coeff(h,bmax)
 data={'h':str(h),'beta_max':str(bmax),'M':M,'Z':[str(x)for x in Z],'Q':[str(x)for x in Q],'C':[str(x)for x in C],'Rz':str(Rz),'Rq':str(Rq),'points':[],'covers':[]}
 for t in map(F,['1.9',2, '2.5',3,4,5,6]):
  beta=1/t;q=interval(Z,Q,Rz,Rq,beta);ell=interval(Z,C,Rz,Rq,beta)
  print('point',t,float(q[0]),float(q[1]),float(ell[1]),flush=True)
  data['points'].append({'T':str(t),'q':[str(x)for x in q],'ell':[str(x)for x in ell],'chiU':str(outward(ell[1]/(1-q[1])))if q[1]<1 else None})
 for t,num in [('1.9',995),(2,940),('2.5',730),(3,570),(4,350),(5,250),(6,190)]:
  beta=1/F(t);qpt=interval(Z,Q,Rz,Rq,beta)[1]
  if qpt>=F(num,1000):
   print('cover nonwin',t,num,float(qpt),flush=True);continue
  try: leaves=certify(Z,Q,Rz,Rq,F(0),beta,num)
  except ValueError as ex:print('cover nonwin',t,num,ex,flush=True);continue
  print('cover PASS',t,num,len(leaves),flush=True);data['covers'].append({'Tmin':str(t),'qU':str(F(num,1000)),'leaves':leaves})
 json.dump(data,open('rows.json','w'),sort_keys=True)
