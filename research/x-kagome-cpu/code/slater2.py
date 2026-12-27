import numpy as np, pair
L=M=2; N=12
b=pair.kagome(L,M)
h=np.zeros((N,N)); ax,ay=1,-1
for i,j,x,y,s,rr,dx,dy in b:
    g=(-1)**x if (s,rr,dx,dy) in ((2,0,0,1),(0,1,1,-1)) else 1
    if x+dx>=L: g*=ax
    if y+dy>=M or y+dy<0: g*=ay
    h[i,j]-=g; h[j,i]-=g
e,v=np.linalg.eigh(h); U=v[:,:N//2]
c=pair.dirac(L,M,ax,ay)
def slater(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(U[up])*np.linalg.det(U[dn])
rng=np.random.default_rng(0)
xs=c.start(30,4)
o,r,er=c.probe(xs,pair.HOST)
for k,x in enumerate(xs[:8]):
    p=slater(x)
    Es=0; Ec=0
    for bb,(i,j) in enumerate(zip(c.bi,c.bj)):
        i,j=int(i),int(j)
        if x[i]==x[j]:
            Es+=0.25; Ec+=0.25; continue
        y=x.copy(); y[i],y[j]=y[j],y[i]
        Es += 0.5*slater(y)/p - 0.25
        Ec += 0.5*r[k,bb,0] - 0.25
    print('psi',p,'cppEL',o[k,2],'from cpp ratios',Ec,'from slater',Es)
