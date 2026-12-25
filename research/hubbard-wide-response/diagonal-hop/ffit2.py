import sys,numpy as np,fit,lfit
F,H,e,ch=fit.load(sys.argv[1]); L=int(sys.argv[2]); nc=int(sys.argv[3]); s=fit.L/L
for spec in ("ch=NM,pos=True","ch=NM","ch=D9"):
    lab,n=lfit.groups(1,nc,**eval(f'dict({spec})',vars(lfit))); lab=lab.reshape(nc,6,128)[:,:3].ravel(); A,B=fit.reduce(F,lab,n),fit.reduce(H,lab,n); E,sd,w=fit.cv(A,B,e,ch,[.01,.03,.1,.3]); print(spec,n,*(f'{a*s*1e5:+.0f}({b*s*1e5:.0f},{x:.2f})' for a,b,x in zip(E,sd,w)))
