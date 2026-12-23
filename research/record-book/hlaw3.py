"""Hydrogen chains: is the fixed-node error per atom independent of length? Then write targets for all open chains."""
import sys,re,csv
from groups import byid
from hlaw import rows
from hlaw2 import af,dm,RS,B
import numpy as np
def lr(N,R):
    r=[q for q in rows(N,R,'none','LR-DMC')]; r=[q for q in r if 'LDA' in q[3]] or r
    return r[0] if r else None
def cbs10(R):
    v=[]
    for m in('SBDMRG','MRCI\\+Q','MRCI-F12\\+Q','ph-AFQMC'):
        r=rows(10,R,'none',m)
        if r: v.append((r[0][0],max(r[0][1],2e-5)))
    if not v: return None
    w=np.array([1/s**2 for _,s in v]); e=np.array([x for x,_ in v]); m=(w*e).sum()/w.sum(); return m,max(w.sum()**-.5,e.std()/max(1,len(e)-1)**.5)
if __name__=='__main__':
    print('fixed-node error per atom at 10 atoms, and test: change of LR-DMC from 10 to N atoms minus change of AFQMC (1e-5 Ha/atom)')
    for R in RS:
        a=lr(10,R); c=cbs10(R); s='%-4g FN error at 10 atoms %5.0f(%.0f)'%(R,(a[0]-c[0])*1e5,np.hypot(a[1],c[1])*1e5)
        for N in(30,50):
            b=lr(N,R)
            for X in('ccpvqz','ccpvtz'):
                p,q=af(10,R,X),af(N,R,X)
                if b and p and q: s+=' | %d %s %+4.0f(%.0f)'%(N,X[4:],((b[0]-a[0])-(q[0]-p[0]))*1e5,np.sqrt(a[1]**2+b[1]**2+p[1]**2+q[1]**2)*1e5); break
        print(s)
