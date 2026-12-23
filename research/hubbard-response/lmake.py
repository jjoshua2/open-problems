"""coefficients of the local response from a fit on all chains. usage: lmake.py state features spec reg out   (spec: arguments of lfit.groups; two specs joined by | are merged)"""
import sys,glob,numpy as np,fit,lfit
state,pat,spec,reg,out=sys.argv[1],sys.argv[2],sys.argv[3],float(sys.argv[4]),sys.argv[5]; F,H,e,ch=fit.load(pat); taus=np.load(sorted(glob.glob(pat+'_[0-9]*.npz'))[0])['taus']; nf=len(taus)
A,B,labs=[],[],[]
for s in spec.split('|'): lab,n=lfit.groups(nf,4,**eval(f'dict({s})',vars(lfit))); A.append(fit.reduce(F,lab,n)); B.append(fit.reduce(H,lab,n)); labs.append((lab,n))
A,B=np.hstack(A),np.hstack(B); print('held out',*[np.round(q,5) for q in fit.cv(A,B,e,ch,[reg])]); mu,(c,)=fit.solve(A,B,e,[reg]); coef=np.zeros(F.shape[1]); i=0
for lab,n in labs: coef+=np.where(lab>=0,c[i:i+n][np.maximum(lab,0)],0.0); i+=n
np.savez(out,state=state,taus=taus,coef=coef,c0=1-mu@c,n=len(e),group=spec,reg=reg,local=1); print('K',A.shape[1],'n',len(e),'c0',1-mu@c)
