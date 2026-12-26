import numpy as np
from math import sqrt,exp,pi,erf
from itertools import product
from scipy.linalg import eigh
import json
# exp(-a r1A²-b r1B²-c r2A²-d r2B²-e r12²); common pi^3 removed.
def pars(p,R):
 a,b,c,d,e=p;M=np.array([[a+b+e,-e],[-e,c+d+e]])
 L=np.array([b*R,d*R]);C=(b+d)*R**2
 return M,L,C
def calc(p,q,R,ZA,ZB):
 A,L,C=pars(p,R);B,K,D=pars(q,R);M=A+B;v=L+K;Q=np.linalg.inv(M);mu=Q@v
 S=np.linalg.det(M)**(-1.5)*np.exp(v@mu-C-D)
 # 2[3/2 Tr(A B M^-1)+(Aμ-L)·(Bμ-K)] from gradients -2(Ax-L)
 T=2*(1.5*np.trace(A@B@Q)+(A@mu-L)@(B@mu-K))
 def V(al,d):return 2*sqrt(al/pi) if abs(d)<1e-14 else erf(sqrt(al)*abs(d))/abs(d)
 en=0
 for i in (0,1):
  al=1/Q[i,i];en-=ZA*V(al,mu[i])+ZB*V(al,mu[i]-R)
 w=V(1/(Q[0,0]+Q[1,1]-2*Q[0,1]),mu[0]-mu[1])
 return S,S*(T+en+w+ZA*ZB/R)
def choices(H):
 out=set()
 # single gaussian located on either nucleus, different exponent, weak pair exponent both signs (PD screen)
 for a,c in product([.25,.5,1,2,4,8],repeat=2):
  for i,j in product(range(2),repeat=2):
   if H=='HeH' and i==j==1 and a+c>4:continue
   for e in [0,.25,.5,-.1]:
    p=[0.,0.,0.,0.,e];p[i]=a;p[2+j]=c
    if np.linalg.det(pars(p,1.)[0])>0 and a+e>0 and c+e>0:out.add(tuple(p))
 # add spanning two-center diffuse orbital with both attraction factors (Gaussian center between)
 for a in [.25,.5,1,2]:
  for e in [0,.25,-.1]:
   out.add((a,a,a,a,e))
 return sorted(out)
def run(H,R,ZA,ZB):
 P=choices(H);N=len(P);print(H,'candidate pool',N,flush=True)
 S=np.zeros((N,N));M=np.zeros((N,N))
 # normalize each primitive first by diagonal overlap
 d=np.array([calc(p,p,R,ZA,ZB)[0]for p in P])**-.5
 # greedy: at each step evaluate candidate projected residual normalized outside current span,
 # only compute rows involving selected choices, and diagonals; choose max residual² / energy scale.
 ds=np.array([calc(p,p,R,ZA,ZB)[1]*d[i]**2 for i,p in enumerate(P)])
 inds=[np.argmin(ds)];v=np.array([1.]);prior=None
 for it in range(24):
  k=inds[-1]
  for i,p in enumerate(P):
   s,h=calc(p,P[k],R,ZA,ZB);S[i,k]=S[k,i]=s*d[i]*d[k];M[i,k]=M[k,i]=h*d[i]*d[k]
  idx=np.ix_(inds,inds);ss=S[idx];hh=M[idx]
  vals,vs=eigh(hh,ss);E=vals[0];v=vs[:,0]
  raw=v*d[inds];raw=raw/np.max(abs(raw))
  print(H,'n',len(inds),'E',E,flush=True)
  out={'H':H,'R':R,'ZA':ZA,'ZB':ZB,'E':E,'basis':[P[i]for i in inds],'c':[str(round(float(x),12))for x in raw]}
  json.dump(out,open(H+'_proposal.json','w'),indent=2)
  if len(inds)>=24:break
  r=(M[:,inds]-E*S[:,inds])@v
  comp=1-np.sum(S[:,inds]*np.linalg.solve(ss,S[:,inds].T).T,axis=1)
  score=np.where(comp>1e-7,r*r/np.maximum(comp,1e-7)/np.maximum(.1,ds-E),0)
  score[inds]=0;k=int(np.argmax(score));inds.append(k)
run('H2',1.4,1,1)
run('HeH',1.4632,2,1)
