"""Shell factor lambda (= 1/m*) against quality of the state, same cells. rs 30 fcc: plain VMC, backflow VMC, own fixed-node Gamma."""
import sys
from mass import *
import json
def dTf(N,z,lat):
    n=(N//2,N//2) if z==0 else (N,0); return hf(3,lat,N,*n)[0]
FN={1.0:{137:(-22494.7,4.6),169:(-22499.8,3.2),229:(-22427.1,3.4)},0.0:{130:(-22618.6,2.2),178:(-22535.2,2.3)}}
from series import series
S=series()
for z in(0.0,1.0):
    t=bulk(3,30,z)[0]*900
    for k in S:
        dim,lat,zz,rs,meth,ref=k
        if dim==3 and lat=='fcc' and zz==z and rs==30 and 'Azadi' in ref:
            d=S[k]; Ns=sorted(d); y=np.array([d[n]['E']-sm(3,'fcc',n,z,30) for n in Ns]); x=np.array([(dTf(n,z,'fcc')-t)*1e6/900 for n in Ns]); s=np.array([max(d[n]['s'],0.05) for n in Ns])
            c,cov,chi=fit(y,np.array([np.ones(len(y)),x]).T,s); print('z',z,meth[:40],Ns,'lam %.3f(%.3f) chi2 %.1f/%d'%(c[1],cov[1,1]**.5,chi,len(Ns)-2),'E',np.round([d[n]['E'] for n in Ns],1))
    D=FN[z]; Ns=sorted(D); y=np.array([D[n][0]-sm(3,'fcc',n,z,30) for n in Ns]); x=np.array([(dTf(n,z,'fcc')-t)*1e6/900 for n in Ns]); s=np.array([D[n][1] for n in Ns])
    if len(Ns)>2:
        c,cov,chi=fit(y,np.array([np.ones(len(y)),x]).T,s); print('   own fixed-node Gamma',Ns,'lam %.3f(%.3f) chi2 %.1f/%d'%(c[1],cov[1,1]**.5,chi,len(Ns)-2),'shell',np.round(x,1))
    else: print('   own fixed-node Gamma',Ns,'lam %.3f(%.3f)'%((y[1]-y[0])/(x[1]-x[0]),np.hypot(*s)/abs(x[1]-x[0])),'shell',np.round(x,1))
