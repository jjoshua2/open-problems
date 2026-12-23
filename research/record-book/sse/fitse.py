"""Combine the plain and low-noise estimators of sse.cpp: regress on the mean-zero control variates."""
import sys,numpy as np
def energy(files,skip=0):
    d=np.concatenate([np.loadtxt(f,ndmin=2)[skip:] for f in files]); n=len(d); out={}
    out['plain']=(d[:,0].mean(),d[:,0].std(ddof=1)/n**.5)
    y=d[:,1]; C=np.stack([d[:,0]-d[:,1],d[:,2],d[:,3]],1); keep=C.std(0)>0; C=C[:,keep]
    A=np.concatenate([np.ones((n,1)),C],1); w,*_=np.linalg.lstsq(A,y,rcond=None); res=y-A@w; s2=(res**2).sum()/(n-A.shape[1]); cov=s2*np.linalg.pinv(A.T@A)
    out['low noise']=(w[0],cov[0,0]**.5); out['bins']=n; return out
if __name__=='__main__': print(energy(sys.argv[1:]))
