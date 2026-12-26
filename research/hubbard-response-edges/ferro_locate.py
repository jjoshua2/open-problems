"""Numerical location only. The sign tests use separate exact arithmetic."""
from ferro import matrices,parts,low
import numpy as np
from scipy.optimize import brentq
def locate():
    model,T,D,f=matrices()
    for sid,sig,B,ids,M,W,d,z in parts(model,T,D,f):
        if sid in (0,6):
            def e(U):return low(M,W,d,U)[0][0]
            if sid==6:
                x=brentq(lambda u:e(u)+11.2,7,13,xtol=2.e-12)
                print('ferro crossing',x,'nearby',e(x-1.e-3),e(x+1.e-3),flush=True)
                q=brentq(lambda u:e(u)-prev(u),3,7,xtol=2.e-12)
                print('earlier crossing',q,prev(q),flush=True)
                break
            prev=lambda u,m=M,w=W,t=d:low(m,w,t,u)[0][0]
if __name__=='__main__':locate()
