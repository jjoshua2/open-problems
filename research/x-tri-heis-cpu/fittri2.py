import sys, numpy as np, pair, fit
from classes_tri import classes
from dirac_build import load, dirac_hopping, projector_f
name=sys.argv[1]; steps=int(sys.argv[2]); seed=int(sys.argv[3])
inst,kind,size,cl=load(name); N=len(cl['coords']); L=size
ax,ay=(1,-1)
h=dirac_hopping(cl,kind,size,ax,ay); f0=projector_f(h)[0]
cls,sg=classes(L)
K=int(cls.max()+1)
v=fit.project(f0,cls,sg,K)
bonds=[(i,j) for i,j,_ in cl['nn']]
c=pair.Cell(N,bonds,1.0,np.ascontiguousarray(f0))
print(name,'K',K,'diff',np.max(np.abs(fit.table(v,cls,sg)-f0)), flush=True)
v,x,H=fit.fit(c,cls,sg,v,steps,S=1200,rate=0.03,eps=1e-3,chains=16,seed=seed,log=5)
np.savez(f'fit_{name}.npz', f=fit.table(v,cls,sg), x=x, hist=H, name=name)
c.f=np.ascontiguousarray(fit.table(v,cls,sg))
x,o,a,_=c.run(np.concatenate([x]*2)[:24],pair.HOST,99,40,40,2,0,mode=0)
m,se=pair.mean_se(o[...,0])
print('measured %.6f +- %.6f'%(m/N,se/N), flush=True)
