"""ffit.py for any stripe period: ffit2.py features L"""
import sys,numpy as np,fit,lfit
F,H,e,ch=fit.load(sys.argv[1]); L=int(sys.argv[2]); s=fit.L/L; nc=F.shape[1]//384; print('n',len(e),'E0',e.mean()/L,'var/L',e.var()/L)
for spec in ("ch=NM,pos=True","ch=NM","ch=D9"):
    lab,n=lfit.groups(1,nc,**eval(f'dict({spec})',vars(lfit))); lab=lab.reshape(nc,6,128)[:,:3].ravel(); A,B=fit.reduce(F,lab,n),fit.reduce(H,lab,n); regs=[.01,.03,.1,.3]; E,sd,w=fit.cv(A,B,e,ch,regs); print(f'{spec:20s} K {n:4d} '+' '.join(f'{r}:{a*s*1e5:+.0f}({b*s*1e5:.0f},ess{x:.2f})' for r,a,b,x in zip(regs,E,sd,w)),flush=True)
