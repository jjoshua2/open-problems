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
site=lambda x,y:x*Ly+y
bonds=[]
for x in range(Lx):
  for y in range(Ly):
    if x+1<Lx: bonds.append((site(x,y),site(x+1,y)))
    if y+1<Ly: bonds.append((site(x,y),site(x,y+1)))
def amp(od, ou):
    # occupation basis amplitude with down orbitals first then up; columns sorted by site
    sd=sorted(np.where(od)[0]); su=sorted(np.where(ou)[0])
    a,ld=np.linalg.slogdet(orb[0][:,sd]); b,lu=np.linalg.slogdet(orb[1][:,su])
    n=od+ou; sp=ou-od
    J=g*np.dot(od,ou)+0.5*n@vc@n+0.5*sp@vs@sp
    return a*b, ld+lu+J
def fsign(o, src, dst):
    lo,hi=min(src,dst),max(src,dst)
    return (-1)**sum(o[lo+1:hi])
lines=open(sys.argv[2]).read().splitlines()
cur=None
for ln in lines:
    t=ln.split()
    if t[0]=='CONF':
        vals=list(map(int,t[1:1+2*Ns]))
        od=np.array(vals[:Ns]); ou=np.array(vals[Ns:])
        sg,lp=amp(od,ou)
        E=8.0*np.dot(od,ou)
        hops=[]
        for a,b in bonds:
            for s,o in ((0,od),(1,ou)):
                if o[a]!=o[b]:
                    src,dst=(a,b) if o[a] else (b,a)
                    o2=o.copy(); o2[src]=0; o2[dst]=1
                    if s==0: sg2,lp2=amp(o2,ou)
                    else: sg2,lp2=amp(od,o2)
                    r=fsign(o,src,dst)*sg2*sg*np.exp(lp2-lp)
                    hops.append((s,src,dst,r))
                    E+=-r
        print('py ELOC', E, 'cpp', t[-1])
        cur=hops; k=0
    elif t[0]=='HOP':
        s,fr,to=int(t[1]),int(t[2]),int(t[3]); r=float(t[-1])
        ps,pf,pt,pr=cur[k]; k+=1
        flag='' if (ps,pf,pt)==(s,fr,to) and abs(pr-r)<1e-9 else '  <-- MISMATCH py %.12f'%(pr,)
        print(' hop',s,fr,to,'cpp %.12f'%r, flag)
