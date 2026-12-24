"""Effective mass from total energies: does it depend on the trial state? Same cells, plain (1998) against our backflow states."""
import sys
from lam import sm,fit
from heg import hf
from heg_table import bulk
import numpy as np
SJ={1:{54:(533450,300),66:(574800,250),114:(603950,250),162:(558100,200),246:(596900,150)},5:{54:(-77790,35),66:(-75830,20),114:(-74335,15),162:(-76190,15),246:(-74430,15)},10:{54:(-53725,10),66:(-53185,10),114:(-52760,10),162:(-53210,5),246:(-52740,5)}}
BF={1:{114:(599798.2,21.6),162:(555085.4,14.0),246:(593262,39)},5:{114:(-75802.8,2.7),162:(-77455.1,1.9),246:(-75849.3,5.3)},10:{114:(-53564.8,1.1),162:(-53505.7,21),246:(-53516.7,2.6)}}
OLD={1:{66:(572036,184)},5:{66:(-76487,98)},10:{66:(-53772.6,15),162:(-53505.7,21)}}
def dT(N): 
    T0,Vx,cl=hf(3,'sc',N,N//2,N//2); return T0
def lam(D,rs,Ns,extra=0.0):
    t=bulk(3,rs,0)[0]*rs*rs*1e6; out=[]
    y=np.array([D[n][0]-sm(3,'sc',n,0.0,rs) for n in Ns]); s=np.array([np.hypot(D[n][1],extra) for n in Ns]); x=np.array([dT(n)*1e6-t for n in Ns])/rs**2
    c,cov,chi=fit(y,np.array([np.ones(len(y)),x]).T,s); return c[1],cov[1,1]**.5,c[0],chi,x
if __name__=='__main__':
    print('check T0*rs^2 units', dT(114), bulk(3,1,0)[0])
    for rs in(1,5,10):
        for nm,D in(('plain 1998',SJ),('ours BF',BF)):
            for Ns in ([114,162,246],[54,66,114,162,246]):
                if not all(n in D[rs] for n in Ns): continue
                l,sl,e,chi,x=lam(D[rs],rs,Ns); print('rs %-3g %-11s N=%-26s L %.3f(%.3f) -> m*/m %.3f(%.3f)  chi2 %.1f/%d'%(rs,nm,Ns,l,sl,1/l,sl/l**2,chi,len(Ns)-2), ' free shell terms',np.round(x).astype(int))
        print()
