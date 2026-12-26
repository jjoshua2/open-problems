"""Test an explicit step along a common rotation of the tied shell, with a bounded multiplier."""
from sampler import State,load,vectors
from shell import moved
from edges import data,signed,hop,summarize
import numpy as np

def score(ly,seed):
    name=f'{ly}_{seed}'
    X=np.load(name+'_x.npz')['X']
    z=np.load(name+'_edge.npz')
    rows,m,oy,stride=[z[k] for k in ('rows','m','o','stride')]
    ox=np.load(name+'.npz')['o'][:,:,:oy.shape[-2]]
    j=(rows,np.arange(X.shape[1]))
    d=load(ly)
    Y,m2=hop(X[j],d['nn'],seed+10000)
    assert np.array_equal(m,m2)
    def ratio(X,base):
        aa,_,norm=vectors(base)
        out=[]
        for t in (.05,-.05):
            st=State(moved(d,t,t))
            other=st.orbit(X,False) if base.shape[2]==8 else st.val(X,False)[...,None,:]
            out.append(vectors(other,norm)[0].sum(-1)/aa.sum(-1))
        return np.tanh((out[0]-out[1])/.4)
    rx=ratio(X,ox); ry=ratio(Y,oy)
    e,w=signed(ox)[2:]
    k=data(ly,seed)[1]
    c=np.zeros_like(w)
    c[j]=stride*w[j]*m[...,0]/(6*ly)*k*(ry-rx[j])**2
    ref={16:-.760047,32:-.758635}[ly]
    # Store enough to evaluate either sign and repeat the chain jackknife.
    np.savez(name+'_shell',rx=rx,ry=ry,c=c)
    return orbital_data(ly,seed)

def orbital_data(ly,seed,alpha=.06):
    name=f'{ly}_{seed}'
    z=np.load(name+'_shell.npz')
    x,c=z['rx'],alpha**2*z['c']
    ox=np.load(name+'.npz')['o'][:,:,:(8 if ly==16 else 1)]
    e,w=signed(ox)[2:]
    f=1-alpha*x
    ref={16:-.760047,32:-.758635}[ly]
    return np.stack([w*e,w,w*f*f*e+c,w*f*f,abs(c),c,w*(f*f-1)*(e-ref)],-1)
if __name__=='__main__':
    import sys
    for a in sys.argv[1:]:
        ly,seed=map(int,a.split('_'))
        print(a,flush=True)
        summarize(score(ly,seed))
