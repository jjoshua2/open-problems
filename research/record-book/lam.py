"""Shell factor lam of every size series computed with one method: E_N = e + lam*dT_N/rs^2 + smooth_N (no other parameter).
Scatter: raw, smooth only, smooth + full HF kinetic shell (lam=1), fitted lam."""
import sys
from series import series
from smooth import smooth
import numpy as np, collections, pickle
from functools import lru_cache
RS={2:tuple(sorted({0.5,1,1.5,2,3,5,7,10,15,20,25,28,30,31,33,34,35,37,38,40,45,50,75,80,100,110,120,125})),3:tuple(sorted({0.1,.2,.3,.4,.5,.6,.7,.8,.9,1,2,3,4,5,6,7,8,9,10,15,20,30,40,50,60,70,80,90,100}))}
@lru_cache(None)
def sm(dim,lat,N,z,rs):
    r=smooth(dim,lat,N,z,(float(rs),)); return 1e6*(r['dx']/rs+float(r['dc'][0]))
def fit(y,X,s):
    W=1/s; A=X*W[:,None]; cov=np.linalg.inv(A.T@A); c=cov@(A.T@(y*W)); chi=((A@c-y*W)**2).sum(); return c,cov,chi
if __name__=='__main__':
    S=series(); out=[]
    for k in sorted(S):
        d=S[k]
        if len(d)<3: continue
        dim,lat,z,rs,meth,ref=k; L=[d[n] for n in sorted(d)]; Ns=[q['N'] for q in L]
        y=np.array([q['E']-sm(dim,lat,q['N'],z,rs) for q in L]); dT=np.array([q['dT'] for q in L]); raw=np.array([q['E'] for q in L]); s=np.array([max(q['s'],0.05) for q in L])
        if np.ptp(dT)<1e-9: continue
        # equal weights plus stat: intrinsic scatter iterated so that chi2=dof
        s0=0.0
        for it in range(60):
            se=np.sqrt(s**2+s0**2); c,cov,chi=fit(y,np.array([np.ones(len(y)),dT]).T,se); dof=max(1,len(y)-2)
            if chi>dof*1.02: s0=np.sqrt(s0**2+ (chi/dof-1)*np.mean(se**2)*0.7+1e-6)
            else: break
        rf=y-c[0]-c[1]*dT; r1=y-dT; r1=r1-r1.mean()
        out.append((k,Ns,c[1],cov[1,1]**.5,c[0],cov[0,0]**.5,s0,raw.std(),(y-y.mean()).std(),r1.std(),rf.std(),np.sqrt(np.mean(s**2)),np.ptp(dT)))
        print('%dD %-10s z%.2f rs%-4g %-30s %-20s N=%-28s lam %6.3f(%.3f) e-bulk %8.1f(%.1f) | scatter raw %8.1f smooth %8.1f lam=1 %7.1f fit %6.1f stat %5.1f'%(dim,lat,z,rs,meth[:30],ref[:20],Ns,c[1],cov[1,1]**.5,c[0],cov[0,0]**.5,raw.std(),(y-y.mean()).std(),r1.std(),rf.std(),np.sqrt(np.mean(s**2))),flush=True)
    pickle.dump(out,open('data/lam.pkl','wb'))
