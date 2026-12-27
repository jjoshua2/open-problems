import numpy as np, pair
c=pair.dirac(2,2,1,-1)
x=c.start(1,5)[0]
f=c.f
def psi(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(f[np.ix_(up,dn)])
o,r,e=c.probe(x[None].astype(np.int32), pair.HOST)
print('x',x,'psi',psi(x),'EL',o[0,2])
E=0
for b,(i,j) in enumerate(zip(c.bi,c.bj)):
    i,j=int(i),int(j)
    if x[i]==x[j]:
        E+=0.25; continue
    y=x.copy(); y[i],y[j]=y[j],y[i]
    rr=psi(y)/psi(x)
    print(b,i,j,'cpp ratio',r[0,b,0],'numpy',rr, 'x_i',x[i])
    E += 0.5*rr - 0.25
print('numpy EL',E)
