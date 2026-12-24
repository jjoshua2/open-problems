"""start for jtrain.py on any cell: linear fit on ffeats output. usage: ginit.py anchor.npz features spec reg out.npz [coefficients to rescale with one number]"""
import sys,numpy as np,pbf,fit,lfit
st,_=pbf.load(sys.argv[1]); F,H,e,ch=fit.load(sys.argv[2]); L=st.geo.L; s=fit.L/L; reg=float(sys.argv[4])
if len(sys.argv)>6: c0=np.load(sys.argv[6])['coef'].reshape(4,-1,128)[:,:3].ravel(); A,B=(F@c0)[:,None].astype(float),(H@c0)[:,None].astype(float); back=lambda c: c[0]*c0
else:
    lab,n=lfit.groups(1,4,**eval(f'dict({sys.argv[3]})',vars(lfit))); lab=lab.reshape(4,6,128)[:,:3].ravel(); A,B=fit.reduce(F,lab,n),fit.reduce(H,lab,n); back=lambda c: np.where(lab>=0,c[np.maximum(lab,0)],0.0)
E,sd,w=fit.cv(A,B,e,ch,[reg]); print('n',len(e),'anchor',e.mean()/L,'gain',E*s,sd*s,'ess',w); mu,(c,)=fit.solve(A,B,e,[reg]); x=np.load(sorted(fit.glob.glob(sys.argv[2]+'_[0-9]*.npz'))[-1])['x'][-128:]; st.save(sys.argv[5],coef=back(c),c0=1-mu@c,taus=[.4],rmax=1,x=x)
