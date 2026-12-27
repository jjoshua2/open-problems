import numpy as np, struct, sys
from itertools import combinations
b=open(sys.argv[1],'rb').read()
Lx,Ly,Ns,Nf=struct.unpack('4i',b[:16]); n=struct.unpack('i',b[16:20])[0]
v=np.frombuffer(b[20:20+8*n])
npair=Ns*(Ns-1)//2
g=v[0]
vc=np.zeros((Ns,Ns)); vs=np.zeros((Ns,Ns)); p=0
for i in range(Ns):
    for j in range(i+1,Ns):
        vc[i,j]=vc[j,i]=v[1+p]; vs[i,j]=vs[j,i]=v[1+npair+p]; p+=1
orb=[v[1+2*npair:1+2*npair+Nf*Ns].reshape(Nf,Ns), v[1+2*npair+Nf*Ns:].reshape(Nf,Ns)]
site=lambda x,y:x*Ly+y
bonds=[]
for x in range(Lx):
  for y in range(Ly):
    if x+1<Lx: bonds.append((site(x,y),site(x+1,y)))
    if y+1<Ly: bonds.append((site(x,y),site(x,y+1)))
def amp(od,ou):
    sd=sorted(np.where(od)[0]); su=sorted(np.where(ou)[0])
    a,ld=np.linalg.slogdet(orb[0][:,sd]); bb,lu=np.linalg.slogdet(orb[1][:,su])
    nn=od+ou; sp=ou-od
    J=g*np.dot(od,ou)+0.5*nn@vc@nn+0.5*sp@vs@sp
    return a*bb, ld+lu+J
def fsign(o,src,dst):
    lo,hi=min(src,dst),max(src,dst)
    return (-1)**sum(o[lo+1:hi])
cs=list(combinations(range(Ns),Nf))
occs=[np.array([1 if k in c else 0 for k in range(Ns)]) for c in cs]
n=len(cs)
SG=np.zeros((n,n)); LA=np.full((n,n),-np.inf)
for i in range(n):
  for j in range(n):
    SG[i,j],LA[i,j]=amp(occs[i],occs[j])
# signed amplitude
A=np.where(SG!=0, SG*np.exp(LA-LA[SG!=0].max()),0)
# Hamiltonian
H=np.zeros((n*n,n*n))
def idx(i,j): return i*n+j
for i in range(n):
  for j in range(n):
    H[idx(i,j),idx(i,j)] += 8*np.dot(occs[i],occs[j])
    for a,bb in bonds:
      for s in (0,1):
        o = occs[i] if s==0 else occs[j]
        if o[a]!=o[bb]:
          src,dst=(a,bb) if o[a] else (bb,a)
          o2=o.copy(); o2[src]=0; o2[dst]=1
          k=cs.index(tuple(np.where(o2)[0]))
          if s==0: H[idx(k,j),idx(i,j)] += -fsign(o,src,dst)
          else: H[idx(i,k),idx(i,j)] += -fsign(o,src,dst)
psi=A.ravel()
El=H@psi/psi
for alpha in [float(x) for x in sys.argv[2:]]:
    p1=psi*(1+alpha*El)
    E=(p1@(H@p1))/(p1@p1)
    print('alpha',alpha,'exact E/site',E/Ns)
print('base exact', (psi@(H@psi))/(psi@psi)/Ns)
