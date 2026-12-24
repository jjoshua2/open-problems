"""start on a longer cell: the coefficients of a trained state times one number, scanned on ffeats samples (median based, one sample near a node can't spoil it). sinit.py anchor.npz features trained.npz out.npz"""
import sys,numpy as np,pbf,fit
st,_=pbf.load(sys.argv[1]); F,H,e,ch=fit.load(sys.argv[2]); t,d=pbf.load(sys.argv[3]); L=st.geo.L; c=d['coef'].ravel(); co=c.reshape(4,-1,128)[:,:F.shape[1]//512].ravel(); a=F.astype(float)@co; h=H.astype(float)@co; import fast
R=fast.Resp(t,(.4,),1); x=d['x'][:64].astype(np.int8); f=R.feat(x)[0].astype(float)@co; m0=np.median(f)+float(d['c0']); m=np.median(a); u=(a-m)/m0; v=(h-e*m)/m0; ok=abs(u)<8*np.std(u[abs(u-np.median(u))<5*np.percentile(abs(u),68)]); print('n',len(e),'left out',(~ok).sum(),'old bracket',m0,'std',u[ok].std(),'anchor',e[ok].mean()/L); best=None
for s in np.arange(.3,1.25,.05):
    A=1+s*u[ok]; B=e[ok]+s*v[ok]; w=A*A; E=(A*B).sum()/w.sum(); r=(A*B-E*w)/w.mean(); q=(E/L,s); print(f's {s:.2f} E {E/L:.5f} +- {r.std()/np.sqrt(len(w))/L:.5f} ess {w.sum()**2/(w*w).sum()/len(w):.3f}'); best=min(best or q,q)
s=best[1]; X=np.concatenate([np.load(g)['x'] for g in sorted(fit.glob.glob(sys.argv[2]+'_[0-9]*.npz'))])[ok]; st.save(sys.argv[4],coef=c*s/m0,c0=1-s*m/m0,taus=[.4],rmax=1,x=X[-128:]); print('saved',s)
