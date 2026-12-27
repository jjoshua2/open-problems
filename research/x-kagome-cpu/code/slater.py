import numpy as np, pair
L=M=2; N=12
b=pair.kagome(L,M)
h=np.zeros((N,N))
ax,ay=1,-1
for i,j,x,y,s,rr,dx,dy in b:
    g=(-1)**x if (s,rr,dx,dy) in ((2,0,0,1),(0,1,1,-1)) else 1
    if x+dx>=L: g*=ax
    if y+dy>=M or y+dy<0: g*=ay
    h[i,j]-=g; h[j,i]-=g
e,v=np.linalg.eigh(h)
print('eigs', np.round(e,6))
U=v[:,:N//2]
c=pair.dirac(L,M,ax,ay)
x=np.array([-1,-1,1,1,1,1,-1,-1,1,-1,1,-1])
def slater(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(U[up])*np.linalg.det(U[dn])
def pairamp(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(c.f[np.ix_(up,dn)])
print('slater', slater(x), 'pair', pairamp(x), 'ratio', pairamp(x)/slater(x))
# compare ratios
o,r,er=c.probe(x[None].astype(np.int32), pair.HOST)
for bb,(i,j) in enumerate(zip(c.bi,c.bj)):
    i,j=int(i),int(j)
    if x[i]==x[j]: continue
    y=x.copy(); y[i],y[j]=y[j],y[i]
    print(i,j,'cpp',r[0,bb,0],'slater',slater(y)/slater(x),'pair',pairamp(y)/pairamp(x))
