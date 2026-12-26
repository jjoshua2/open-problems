"""Independent neighbor enumeration, full signed rebuilds and two stochastic-estimator checks."""
import numpy as np
from neighbor import Neighbors,load,sample
from sampler import State
from validate import connected
from inverse_data import base
from action_study import values,matrix
from direct_stats import combine

def test(ly,i):
    a=sample(ly,'direct')
    st=Neighbors(load(ly));ordinary=State(load(ly));bare=base(ly)
    X=a['X'][i,:1]
    z=st.edges(X,a['x'][i,:1],a['w'])[0]
    Y,h=connected(X[0],st.d)
    def component(st):
        o=np.stack([st.shift(Y,b,False) for b in range(len(a['w']))],-2)
        # amplitudes only. Energy slot is unused.
        o[...,2]=0.
        l,s,_=combine(o,a['w'])
        return l,s
    l,s=component(ordinary);b,t=component(bare)
    W=np.stack([s[0]*t*np.exp(b-l[0]),s[0]*s*np.exp(l-l[0])],1)
    full=h@values(W)/st.L
    pred=h[0]*values(z[:1])[0]/st.L-values(z[1:]).sum(0)/st.L
    bare_edge=st.edges(X,a['x'][i,:1],a['w'],False)[0]
    err=max(abs(full-pred))
    print(ly,i,len(h)-1,'max basis action error',err,'bare-only difference',max(abs(bare_edge[:,0]-z[:,0])),flush=True)
    assert err<1e-8 and max(abs(bare_edge[:,0]-z[:,0]))<1e-9
if __name__=='__main__':
    for ly in (16,32):
        for i in (0,71):test(ly,i)
