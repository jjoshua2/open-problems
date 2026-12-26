"""Hydrogen chains: (1) is the basis-set correction per atom the same at 10, 30 and 50 atoms? (2) targets for every open chain."""
import sys,re
from groups import byid
from hlaw import rows
import numpy as np
RS=[1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6]; B=['sto6g','ccpvdz','ccpvtz','ccpvqz','ccpv5z']
def af(N,R,b):
    r=rows(N,R,b,'ph-AFQMC',ref='Motta'); return r[0] if r else None
def dm(N,R,b):
    r=[q for q in rows(N,R,b,'DMRG|FCI|LDMRG')]; return r[0] if r else None
if __name__=='__main__':
    print('AFQMC available per basis (N: number of R):',{b:{N:sum(af(N,R,b) is not None for R in RS) for N in(10,30,50)} for b in B})
    print('DMRG available:',{b:{N:sum(dm(N,R,b) is not None for R in RS) for N in(10,30,50)} for b in B})
    for Y,X in(('ccpvdz','ccpvtz'),('ccpvtz','ccpvqz'),('ccpvqz','ccpv5z')):
        for N in(30,50):
            L=[]
            for R in RS:
                a=[af(10,R,Y),af(10,R,X),af(N,R,Y),af(N,R,X)]
                if None in a: continue
                p=a[2][0]+a[1][0]-a[0][0]; s=np.sqrt(sum(q[1]**2 for q in a)); L.append((R,(p-a[3][0])*1e5,s*1e5,(a[1][0]-a[0][0])*1e5))
            if L: print(Y,'->',X,'N',N,'miss in 1e-5 Ha/atom:',' '.join('%g:%+.0f(%.0f)'%q[:3] for q in L),'| correction itself',[round(q[3]) for q in L][:10],'rms miss %.0f, rms/err %.1f'%(np.sqrt(np.mean([q[1]**2 for q in L])),np.sqrt(np.mean([(q[1]/q[2])**2 for q in L]))))
