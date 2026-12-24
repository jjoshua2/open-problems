"""held-out energy of anchor + response: own fit and carried coefficients with one number. ffit3.py features L [coef.npy or state.npz ...]"""
import sys,numpy as np,fit,lfit
F,H,e,ch=fit.load(sys.argv[1]); L=int(sys.argv[2]); s=fit.L/L; nc=F.shape[1]//384; E0=e.mean()/L; print('n',len(e),'E0',round(E0,6),'var/L',e.var()/L); regs=[.03,.1,.3,1]
def show(nm,A,B,regs): E,sd,w=fit.cv(A,B,e,ch,regs); print(f'{nm:20s} K {A.shape[1]:4d} '+' '.join(f'{r}: {E0+a*s:.5f} ({a*s*1e5:+.0f}({b*s*1e5:.0f}),ess{x:.2f})' for r,a,b,x in zip(regs,E,sd,w)),flush=True)
lab,n=lfit.groups(1,nc,ch=lfit.NM); lab=lab.reshape(nc,6,128)[:,:3].ravel(); A,B=fit.reduce(F,lab,n),fit.reduce(H,lab,n); show('own fit',A,B,regs)
for f in sys.argv[3:]:
    c=np.load(f); c=c['coef'] if f.endswith('.npz') else c; a,b=(F@c)[:,None].astype(float),(H@c)[:,None].astype(float); show(f,a,b,[1e-4]); sd=A.std(0)*1.; show(f+' + own',np.hstack([a,A]),np.hstack([b,B]),regs)
