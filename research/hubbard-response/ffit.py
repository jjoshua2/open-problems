"""linear fit on ffeats output for any length: held-out gain per site, and the best multiple of a given set of coefficients. usage: ffit.py features L [coef state]"""
import sys,numpy as np,fit,lfit
F,H,e,ch=fit.load(sys.argv[1]); L=int(sys.argv[2]); s=fit.L/L; print('n',len(e),'E0',e.mean()/L,'var/L',e.var()/L)
def show(nm,A,B,regs): E,sd,w=fit.cv(A,B,e,ch,regs); print(f'{nm:28s} K {A.shape[1]:4d} '+' '.join(f'{r}:{a*s*1e5:+.0f}({b*s*1e5:.0f},ess{x:.2f})' for r,a,b,x in zip(regs,E,sd,w)),flush=True)
for spec in ("ch=NM,pos=True","ch=NM","ch=D9"):
    lab,n=lfit.groups(1,4,**eval(f'dict({spec})',vars(lfit))); lab=lab.reshape(4,6,128)[:,:3].ravel(); show(spec,fit.reduce(F,lab,n),fit.reduce(H,lab,n),[.01,.03,.1,.3])
for f in sys.argv[3:]: c=np.load(f)['coef'].reshape(4,-1,128)[:,:3].ravel(); show(f+' (one number)',(F@c)[:,None].astype(float),(H@c)[:,None].astype(float),[1e-4])
