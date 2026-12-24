"""state with the response fitted on all samples: fmake.py state features spec reg out   (features of ffeats.py, any stripe period)"""
import sys,numpy as np,pbf,fit,lfit
st,d=pbf.load(sys.argv[1]); F,H,e,ch=fit.load(sys.argv[2]); nc=F.shape[1]//384; lab,n=lfit.groups(1,nc,**eval(f'dict({sys.argv[3]})',vars(lfit))); lab=lab.reshape(nc,6,128)[:,:3].ravel(); A,B=fit.reduce(F,lab,n),fit.reduce(H,lab,n); mu,(c,)=fit.solve(A,B,e,[float(sys.argv[4])]); coef=np.where(lab>=0,c[np.maximum(lab,0)],0.0); a=1-mu@c+A@c
st.save(sys.argv[5],coef=coef,c0=1-mu@c,taus=[.4],rmax=1,x=d['x'] if 'x' in d else np.load(sys.argv[2]+'_chain.npz')['x']); print('K',n,'samples',len(e),'c0',1-mu@c,'factor mean, spread, least',a.mean(),a.std(),a.min())
