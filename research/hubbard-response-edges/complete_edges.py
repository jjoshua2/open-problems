"""Replay archived edge choices or generate independent chains for the combined test."""
import sys,time
import numpy as np
from edges import hop
from sampler import State,load

def sample(ly,seed,burn):
    t=time.time()
    st=State(load(ly))
    X,ll,info=st.sample(20,seed,32,burn,3)
    rows=np.arange(0,32,2)[:,None]+np.random.default_rng(seed+20000).integers(2,size=(16,20))
    y,m=hop(X[rows,np.arange(20)],st.d['nn'],seed+10000)
    print(ly,seed,'starts',time.time()-t,info,flush=True)
    data=dict(X=X,ll=ll,info=info,rows=rows,m=m,stride=2,burn=burn)
    name=f'{ly}_{seed}'
    np.savez(name+'_freshstarts',**data)
    out=[]
    for b in range(8):
        v=st.shift(np.concatenate([X,y]),b,True)
        out.append(v)
        print(ly,seed,b,time.time()-t,flush=True)
    o=np.stack(out,2)
    assert np.max(abs(ll-o[:32,:,0,0]))<1.e-7
    np.savez_compressed(name+'_fresh',**data,x=o[:32],y=o[32:])

def complete():
    t=time.time()
    z=np.load('runs.npz')
    st=State(load(32))
    data={}
    for seed in [735,791]:
        k=f'32_{seed}_'
        rows=z[k+'edge_rows']
        y,m=hop(z[k+'x_X'][rows,np.arange(20)],st.d['nn'],seed+10000)
        assert np.array_equal(m,z[k+'edge_m'])
        out=[z[k+'edge_o'][...,0,:]]
        for b in range(1,8):
            out.append(st.shift(y,b,True))
            print(seed,b,time.time()-t,flush=True)
        data[k+'y']=np.stack(out,2)
        np.savez_compressed('joint-edges',**data)

if __name__=='__main__':
    if len(sys.argv)==1: complete()
    else: sample(*map(int,sys.argv[1:]))
