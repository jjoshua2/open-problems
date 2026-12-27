import sys, numpy as np, pair, cells
name=sys.argv[1]; fn=sys.argv[2]; L,M,b,J=cells.cell(name); N=L*M; openb=name.startswith('sso')
z=np.load(fn); c=pair.Cell(N,b,J,z['f'])
x=np.concatenate([z['x']]*(32//len(z['x'])+1))[:32]
x,o,a,xs=c.run(x,pair.HOST,77,150,40,4,0,mode=0); X=xs.reshape(-1,N).astype(np.int32); S=len(X)
ob,rb,err=c.probe(X,pair.HOST); R=rb[...,0]
xy=np.stack([np.arange(N)//M,np.arange(N)%M],1)
def sid(i,j):
    d=xy[i]-xy[j]
    if not openb: d=np.minimum(d%L,(-d)%L)
    else: d=np.abs(d)
    return tuple(sorted(d.tolist()))
bi,bj=c.bi,c.bj; anti=X[:,bi]!=X[:,bj]
SS={}
def Vmat(vs):
    V=np.zeros((N,N))
    for i in range(N):
        for j in range(i+1,N):
            V[i,j]=V[j,i]=vs.get(sid(i,j),0.0)
    return V
def evaluate(vs):
    V=Vmat(vs); F=X.astype(float)@V; si=X[:,bi].astype(float); sj=X[:,bj].astype(float)
    lr=-2*si*(F[:,bi]-V[bi,bj]*sj)-2*sj*(F[:,bj]-V[bj,bi]*si)
    e=np.where(anti,0.5*c.J*R*np.exp(np.clip(lr,-40,40))-c.J/4,c.J/4).sum(1)
    logJ=np.zeros(S)
    Xf=X.astype(float)
    logJ=0.5*np.einsum('si,ij,sj->s',Xf,V,Xf)
    lw=2*(logJ-logJ.max()); w=np.exp(lw)
    Er=(w*e).sum()/w.sum(); ess=w.sum()**2/(w*w).sum()/S
    # chain se
    C=32; ec=e.reshape(C,-1); wc=w.reshape(C,-1); ech=(wc*ec).sum(1)/wc.sum(1)
    return e.mean()/N, Er/N, ech.std(ddof=1)/np.sqrt(C)/N, ess
print(name,'samples',S,'host', evaluate({}))
for v1 in [-0.06,-0.04,-0.03,-0.02,-0.01,0.01,0.02,0.03,0.04,0.06]:
    print('nn',v1, 'unweighted %.6f reweighted %.6f(%.6f) ess %.3f'%evaluate({(0,1):v1}))
for s,lab in [((1,1),'diag'),((0,2),'axial2')]:
    for v2 in [-0.03,-0.015,0.015,0.03]:
        print(lab,v2,'unweighted %.6f reweighted %.6f(%.6f) ess %.3f'%evaluate({s:v2}))
for v1 in [-0.03,-0.02,-0.01,0.01,0.02]:
    for v2 in [-0.02,-0.01,0.01,0.02]:
        print('nn',v1,'diag',v2,'unweighted %.6f reweighted %.6f(%.6f) ess %.3f'%evaluate({(0,1):v1,(1,1):v2}))
