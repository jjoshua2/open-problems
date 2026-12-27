import sys, numpy as np, pair, cells
name='ss-16x16-0.8'; L,M,b,J=cells.cell(name); N=L*M
z=np.load('host16.npz'); c=pair.Cell(N,b,J,z['f'])
x=np.concatenate([z['x']]*2)[:32]
x,o,a,xs=c.run(x,pair.HOST,77,100,20,4,0,mode=0); X=xs.reshape(-1,N).astype(np.int32)
ob,rb,err=c.probe(X,pair.HOST); R=rb[...,0]
xy=np.stack([np.arange(N)//M,np.arange(N)%M],1)
def shell_id(i,j):
    d=np.abs(xy[i]-xy[j]); d=np.minimum(d,L-d); return tuple(sorted(d))
bi,bj=c.bi,c.bj
def Eloc(vfun):
    V=np.zeros((N,N))
    for i in range(N):
        for j in range(N):
            if i!=j: V[i,j]=vfun(shell_id(i,j))
    F=X@V; si=X[:,bi].astype(float); sj=X[:,bj].astype(float)
    lr=-2*si*(F[:,bi]-V[bi,bj]*sj)-2*sj*(F[:,bj]-V[bj,bi]*si)
    anti=X[:,bi]!=X[:,bj]
    e=np.where(anti,0.5*c.J*R*np.exp(np.clip(lr,-40,40))-c.J/4,c.J/4).sum(1)
    return e.mean()/N, e.std()/np.sqrt(len(e))/N
print('host', Eloc(lambda s:0.0))
for v1 in [-0.1,-0.05,-0.02,-0.01,0.01,0.02,0.05,0.1]:
    print('nn', v1, Eloc(lambda s,v1=v1: v1 if s==(0,1) else 0.0))
for v2 in [-0.05,-0.02,0.02,0.05]:
    print('nnn diag', v2, Eloc(lambda s,v2=v2: v2 if s==(1,1) else 0.0))
    print('dist2 axial', v2, Eloc(lambda s,v2=v2: v2 if s==(0,2) else 0.0))
