"""Off-node oracle for signed states. Evaluate two independent rank-one lines."""
import numpy as np
from check import evaluate

def smooth(z,i,j,g,x,w,direction=0):
    assert w[0]==0
    f=z['f']
    up,dn=np.where(x>0)[0],np.where(x<0)[0]
    inv=np.linalg.inv(f[up][:,dn])
    # A fixed configuration selects a line through an entry of the spin minor.
    # For *every* swapped spin configuration the perturbation is rank <= 1.
    k=np.argsort(abs(inv).ravel())[-1-direction]
    a,b=np.unravel_index(k,inv.shape)
    lo,hi=dn[a],up[b]
    dist=max(.004,3./abs(inv[a,b]))
    val=[]
    for shift in [dist,-dist]:
        t=f.copy()
        t[np.ix_([lo,hi],[lo,hi])]+=shift
        sig,lg,col,_=evaluate(dict(z,f=t),i,j,g,x)
        val.append((sig,lg,col@w))
    offset=max(lg for sig,lg,c in val)
    v=sum(sig*np.exp(lg-offset)*c for sig,lg,c in val)*.5
    return offset+np.log(abs(v))+1j*np.pi*(v<0)
