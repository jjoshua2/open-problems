"""Are the listed FN-DMC fluid energies of the fcc cells Gamma-point energies? Own fixed-node runs (same nodes) against the list, rs 30."""
import sys
import re,numpy as np
from lam import sm
from heg import hf
from heg_table import bulk
from groups import *
own={}
for f,k in (('229_0',(229,0)),('169_0',(169,0)),('137_0',(137,0)),('89_89',(89,89)),('65_65',(65,65))):
    t=open(f'fcc/out_{f}_30.txt').read(); m=re.search(r'^DMC E/N (\S+) \+- (\S+)',t,re.M); v=re.search(r'^VMC E/N (\S+) \+- (\S+)',t,re.M)
    own[k]=(float(m[1]),float(m[2]),float(v[1]),float(v[2]))
chi=0
for (a,b),o in own.items():
    N=a+b; i=f'HEG3D/fcc_{N}_P_{a}_{b}_30'; z=(a-b)/N; T0=hf(3,'fcc',N,a,b)[0]; t,x,c=bulk(3,30,z); dT=1e6*(T0/900-t); s=sm(3,'fcc',N,z,30)
    L={r['method']+' '+str(r['ansatz']):(r['E']/N*1e6,r['s']/N*1e6) for r in byid[i]}
    d=o[0]-L['FN-DMC SJ'][0]; chi+=(d/o[1])**2
    print(N,(a,b),'dT %.1f smooth %.1f'%(dT,s),'own DMC %.1f(%.1f)'%o[:2],'listed DMC %.1f'%L['FN-DMC SJ'][0],'diff %.1f = %.1f sigma'%(d,d/o[1]),'| own VMC %.1f listed VMC SJ %.1f'%(o[2],L['VMC SJ'][0]))
    own[(a,b)]=o+(dT,s,L['FN-DMC SJ'][0],L['VMC SJ'][0])
print('chi2 %.0f for 5 cells'%chi)
for z in ((229,0),(169,0),(137,0)),((89,89),(65,65)):
    q=np.array([own[k] for k in z]); 
    for nm,col,err in (('own DMC',0,q[:,1]),('own VMC',2,q[:,3]),('listed DMC',6,np.full(len(q),1.)),('listed VMC',7,np.full(len(q),1.))):
        y=q[:,col]-q[:,5]; A=np.array([np.ones(len(q)),q[:,4]]).T/err[:,None]; cov=np.linalg.inv(A.T@A); c=cov@A.T@(y/err); print('  z',z[0],nm,'shell factor %.2f(%.2f)  e_inf %.1f(%.1f)'%(c[1],cov[1,1]**.5,c[0],cov[0,0]**.5))
