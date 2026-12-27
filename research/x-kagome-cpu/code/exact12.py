import itertools, numpy as np, pair
L=M=2; N=12; n=6
b=pair.kagome(L,M)
h=np.zeros((N,N)); ax,ay=1,-1
for i,j,x,y,s,rr,dx,dy in b:
    g=(-1)**x if (s,rr,dx,dy) in ((2,0,0,1),(0,1,1,-1)) else 1
    if x+dx>=L: g*=ax
    if y+dy>=M or y+dy<0: g*=ay
    h[i,j]-=g; h[j,i]-=g
e,v=np.linalg.eigh(h); U=v[:,:n]
c=pair.dirac(L,M,ax,ay)
def slater(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(U[up])*np.linalg.det(U[dn])
cfgs=[]
for ups in itertools.combinations(range(N), n):
    x=-np.ones(N,int); x[list(ups)]=1; cfgs.append(x)
X=np.array(cfgs)
o,r,er=c.probe(X.astype(np.int32), pair.HOST)
num_s=den_s=num_c=den_c=0
ns=0
for k,x in enumerate(X):
    p=slater(x)
    if abs(p)<1e-10:
        ns+=1; continue
    Es=0
    for i,j in zip(c.bi,c.bj):
        i,j=int(i),int(j)
        if x[i]==x[j]: Es+=0.25
        else:
            y=x.copy(); y[i],y[j]=y[j],y[i]
            Es += 0.5*slater(y)/p - 0.25
    w=p*p
    num_s += w*Es; den_s += w
    num_c += w*o[k,2]; den_c += w
print('singular',ns,'exact Slater E/N',num_s/den_s/N,'cpp EL weighted by slater^2',num_c/den_c/N)
