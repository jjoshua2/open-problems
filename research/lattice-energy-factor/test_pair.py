import sys; sys.path[:0]=[__import__("os").path.dirname(__import__("os").path.abspath(__file__))]
import numpy as np, pair, small_cells, time
from small_cells import spinH
r=np.random.default_rng(1); N=16; bonds=small_cells.sq(4,4,.5); f=r.standard_normal((16,16)); f=f+f.T; st,H=spinH(16,bonds)
b=small_cells.bits(st,16); up=np.nonzero(b)[1].reshape(-1,8); dn=np.nonzero(~b)[1].reshape(-1,8); psi=np.linalg.det(f[up[:,:,None],dn[:,None,:]])*1.
# order convention: rows sorted up sites, columns sorted down sites -> spin basis sign = parity of the interleaving
psi*=(-1.)**(np.where(b,np.arange(16),0).sum(1)); psi/=np.linalg.norm(psi)
c=pair.Cell(16,[q[:2] for q in bonds],[q[2] for q in bonds],f); EL=(H@psi)/psi; m=psi@H@psi; R0=((H-__import__('scipy').sparse.diags(H.diagonal())).power(2)@psi**2)/psi**2; q=5*16; t=.1; a=1/(1+(R0/q)**2); F=np.exp(-t*a*(EL-m))*(1-t*(1-a)*(EL-m))
k=r.choice(len(st),100,p=psi**2); x=np.where((st[k][:,None]>>np.arange(16))&1,1,-1); tw=pair.factor(t,m,q); o,rb,e=c.probe(x,tw); print("E_L",abs(o[:,2]/EL[k]-1).max(),"F",abs(o[:,3]/F[k]-1).max(),"pivot",e.max())
w=np.zeros(3)
for s in range(100):
    for g,(i,j,_) in enumerate(bonds):
        if x[s,i]!=x[s,j]: u=np.searchsorted(st,st[k[s]]^((1<<i)|(1<<j))); w=np.maximum(w,[abs(rb[s,g,0]*psi[k[s]]/psi[u]-1),abs(rb[s,g,1]/EL[u]-1),abs(rb[s,g,2]/F[u]-1)])
print("ratio, E_L(x_b), F(x_b)",w)
f1=psi*F; ex=f1@(H@f1)/(f1@f1); _,o,ac,_=c.run(c.start(64),tw,1,200,2000,1); print("exact",ex,"sampled",pair.mean_se(o[...,3]))
_,o,ac,_=c.run(c.start(64),tw,1,200,4000,1,mode=0); W=o[...,2]**2; print("reweighted from host",pair.jack(lambda i:(W[i]*o[i][...,3]).sum()/W[i].sum(),64),"host",m,pair.mean_se(o[...,0]))
for L in(6,8,12):
    c=pair.dirac(L,L); t0=time.time(); x,o,a,_=c.run(c.start(16),pair.HOST,1,60,30,2,0); t1=time.time(); _,p,a,_=c.run(x,pair.factor(.3,np.mean(o[...,0]),1.5*np.median(o[...,1])),1,20,20,2); print(3*L*L,[v/3/L/L for v in pair.mean_se(o[...,0])],[v/3/L/L for v in pair.mean_se(p[...,3])],t1-t0,time.time()-t1)
