import numpy as np, math
from scipy.signal import convolve2d
from collections import Counter
from itertools import product
def hist(mode):
 plus=[i for i in range(16) if (i%4+(i//4 if mode=='Q' else 0))%2==0];pm=sum(1<<i for i in plus)
 out=Counter()
 for p in range(65536):
  r=(p&pm).bit_count();s=p.bit_count()-r
  e=sum(((p>>i)&1)*((p>>(i+1))&1) for i in range(16) if i%4!=3)+sum(((p>>i)&1)*((p>>(i+4))&1) for i in range(12))
  out[r,s,e]+=1
 return out
H={mode:hist(mode) for mode in ('Q','stripe')}
def sqhist(T,V,mode):
 A=np.zeros((9,9))
 for (r,s,e),cnt in H[mode].items():A[r,s]+=cnt*math.exp(-4*V*e/(3*T))
 B=convolve2d(A,A,mode='full');C=convolve2d(B,B,mode='full')
 return np.array([C[r,32-r] for r in range(33)])
def ringhist(T,V):
 D=np.zeros(17)
 for x in (0,1):
  A={(x,x,0):1.} # first x in plus
  for i in range(1,32):
   B={}
   for (p,r,s),w in A.items():
    for q in (0,1):
     y=(q,r+(q if i%2==0 else 0),s+(q if i%2 else 0))
     if y[1]>16 or y[2]>16: continue
     B[y]=B.get(y,0)+w*math.exp(-V*p*q/T)
   A=B
  for (p,r,s),w in A.items():
   if r+s==16:D[r]+=w*math.exp(-V*p*x/T)
 return D
def free(d,T):
 a,b=(32,1) if d==1 else (8,8);N=a*b;k=N//2
 w0=0;Z=np.zeros(k+1);Z[0]=1;A=Z*0;B=Z*0;Q=Z*0
 for i,j in product(range(a),range(b)):
  x,y=math.cos(2*math.pi*i/a),math.sin(2*math.pi*i/a)
  w=math.exp(2*(x+(math.cos(2*math.pi*j/b) if d==2 else 0))/T);w0+=w
  for n in range(k,0,-1):
   Q[n]+=w*(Q[n-1]+2*(x*A[n-1]+y*B[n-1])+Z[n-1])
   A[n]+=w*(A[n-1]+x*Z[n-1]);B[n]+=w*(B[n-1]+y*Z[n-1]);Z[n]+=w*Z[n-1]
 c=d*(.25-Q[k]/Z[k]/N**2)
 return math.log(Z[k]),c,math.log(w0/N)*k
def test(d,V,T,mode):
 N=32 if d==1 else 64;k=N//2
 logZ,c,hw=free(d,T);ZL=logZ-V*N*c/T
 logdim=math.log(math.comb(N,k));Einf=V*d*k*(k-1)/(N-1)
 ZL=max(ZL,logdim-Einf/T)
 r=np.arange(k+1);m=(4*r/N-1)**2
 ds=np.array([math.comb(k,i)**2 for i in r],dtype=float)
 ah=ringhist(T,V) if d==1 else sqhist(T,V,mode)
 gap=hw+math.log(sum(ah))-ZL
 direct=min((hw+math.log(sum(ah*np.exp(l*N*m)))-ZL)/(l*N) for l in [.025,.05,.075,.1,.125,.15,.175,.2,.25,.3,.4,.5,.6,.75,1,1.25,1.5,2])
 # Renyi bound entropy deficit, then uniform moment distribution tilt
 D=1e9
 for alpha in [1.125,1.25,1.5,2,3]:
  af=ringhist(T/alpha,V) if d==1 else sqhist(T/alpha,V,mode)
  h=free(d,T/alpha)[2]+math.log(sum(af))
  D=min(D,(h-alpha*ZL+(alpha-1)*logdim)/(alpha-1))
 ent=min((D+math.log(sum(ds*np.exp(l*N*m)))-logdim)/(l*N) for l in [.025,.05,.075,.1,.125,.15,.175,.2,.25,.3,.4,.5,.6,.75,1,1.25,1.5,2])
 return direct,ent,gap/N,D/N
def tile0(T,V):
 c=np.zeros(17);p=np.zeros(17);q=np.zeros(17)
 for x in range(65536):
  k=x.bit_count();e=sum(((x>>i)&1)*((x>>(i+1))&1) for i in range(16) if i%4!=3)+sum(((x>>i)&1)*((x>>(i+4))&1) for i in range(12))
  w=math.exp(-V*e/T);c[k]+=w;p[k]+=w*(x&1);q[k]+=w*((x>>1)&1)
 D=np.convolve(c,c)
 Z=np.convolve(D,D)[32]
 seam=16*(np.convolve(np.convolve(p,p),D)[32]+np.convolve(np.convolve(q,q),D)[32])/Z
 return math.log(Z)-V*seam/T
from functools import lru_cache
tile0=lru_cache(None)(tile0)
def test2(d,V,T,mode):
 N=32 if d==1 else 64;k=N//2
 logZ,c,hw=free(d,T);ZL=logZ-V*N*c/T
 logdim=math.log(math.comb(N,k));Einf=V*d*k*(k-1)/(N-1)
 ZL=max(ZL,logdim-Einf/T, math.log(sum(ringhist(T,V))) if d==1 else tile0(T,V))
 a,b=(32,1)if d==1 else (8,8)
 zz=0;cc=0
 for i,j in product(range(a),range(b)):
  x=math.cos(2*math.pi*i/a)
  w=math.exp(2*(x+(math.cos(2*math.pi*j/b) if d==2 else 0))/T);zz+=w;cc+=w*x
 Ve=V-T*math.log(1-(cc/zz)**2)/(2*d)
 r=np.arange(k+1);m=(4*r/N-1)**2
 ah=ringhist(T,Ve) if d==1 else sqhist(T,Ve,mode)
 gap=hw+math.log(sum(ah))-ZL
 direct=min(((hw+math.log(sum(ah*np.exp(l*N*m)))-ZL)/(l*N),l) for l in [.025,.05,.075,.1,.125,.15,.175,.2,.25,.3,.4,.5,.6,.75,1,1.25,1.5,2])
 return direct,gap/N
for V in [1,2,4]:
 print('V',V)
 for T in [2,3,4,5,6,7,8,12,16,24]:
  print(T,'Q',test2(2,V,T,'Q'),'stripe',test2(2,V,T,'stripe'),'ring',test2(1,V,T,'Q'))