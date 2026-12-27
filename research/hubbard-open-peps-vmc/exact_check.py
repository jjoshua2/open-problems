import numpy as np, struct, sys
from itertools import combinations
def load(p):
    b=open(p,'rb').read()
    Lx,Ly,Ns,Nf=struct.unpack('4i',b[:16]); n=struct.unpack('i',b[16:20])[0]
    v=np.frombuffer(b[20:20+8*n])
    return Lx,Ly,Ns,Nf,v
Lx,Ly,Ns,Nf,v=load(sys.argv[1])
npair=Ns*(Ns-1)//2
g=v[0]
vc=np.zeros((Ns,Ns)); vs=np.zeros((Ns,Ns))
p=0
for i in range(Ns):
    for j in range(i+1,Ns):
        vc[i,j]=vc[j,i]=v[1+p]; vs[i,j]=vs[j,i]=v[1+npair+p]; p+=1
orb=[v[1+2*npair:1+2*npair+Nf*Ns].reshape(Nf,Ns), v[1+2*npair+Nf*Ns:].reshape(Nf,Ns)]
print('g',g,'vc max',abs(vc).max(),'vs max',abs(vs).max())
combs=list(combinations(range(Ns),Nf))
nc=len(combs)
site=lambda x,y:x*Ly+y
bonds=[]
for x in range(Lx):
  for y in range(Ly):
    if x+1<Lx: bonds.append((site(x,y),site(x+1,y)))
    if y+1<Ly: bonds.append((site(x,y),site(x,y+1)))
occs=np.array([[1 if k in c else 0 for k in range(Ns)] for c in combs])
idx={c:i for i,c in enumerate(combs)}
def moves(c):
    s=set(c); res=[]
    for a,b in bonds:
        if (a in s)!=(b in s):
            src,dst=(a,b) if a in s else (b,a)
            ns=tuple(sorted((s-{src})|{dst}))
            lo,hi=min(src,dst),max(src,dst)
            cnt=sum(1 for k in s if lo<k<hi)
            res.append((idx[ns], (-1)**cnt))
    return res
M=[moves(c) for c in combs]
D=[]
for s in (0,1):
    sg=np.zeros(nc); lp=np.full(nc,-np.inf)
    for i,c in enumerate(combs):
        a,l=np.linalg.slogdet(orb[s][:,list(c)])
        sg[i]=a; lp[i]=l
    D.append((sg,lp))
# log amplitude matrix: rows down config, cols up config. convention: down first
LA=np.zeros((nc,nc)); SG=np.zeros((nc,nc))
for idn in range(nc):
    for iu in range(nc):
        nd=occs[idn]; nu=occs[iu]
        n=nd+nu; sp=nu-nd
        J=g*np.dot(nd,nu)+0.5*n@vc@n+0.5*sp@vs@sp
        SG[idn,iu]=D[0][0][idn]*D[1][0][iu]
        LA[idn,iu]=D[0][1][idn]+D[1][1][iu]+J
W=np.where(SG!=0, np.exp(2*LA), 0)
Z=W.sum()
EZ=0
for idn in range(nc):
    for iu in range(nc):
        if W[idn,iu]==0: continue
        E=8.0*np.dot(occs[idn],occs[iu])
        for j,fs in M[idn]:
            if SG[j,iu]!=0:
                E += -fs*SG[j,iu]*SG[idn,iu]*np.exp(LA[j,iu]-LA[idn,iu])
        for j,fs in M[iu]:
            if SG[idn,j]!=0:
                E += -fs*SG[idn,j]*SG[idn,iu]*np.exp(LA[idn,j]-LA[idn,iu])
        EZ+=W[idn,iu]*E
print('exact E', EZ/Z, 'per site', EZ/Z/Ns)
