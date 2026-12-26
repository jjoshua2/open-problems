"""Can translations be compressed into a single checkpoint? Compare aligned orbital averages."""
import numpy as np
from sampler import State,load
from edges import hop
import time

def shifted(d,b):
    L=int(d['L']);ly=L//6
    i=np.roll(np.arange(L).reshape(6,ly),-b,1).ravel()
    for k in ('nb','nbB','nn','nbS'):assert np.array_equal(d[k][i],i[d[k]])
    for k in ('w','u','v'):np.testing.assert_allclose(d[k][np.ix_(i,i)],d[k])
    e={}
    for k in ['h','h0','B','e','e0']:e[k]=d[k][:,i]
    for k in ['eta','t0','t']:e[k]=d[k][i]
    # A spin phase flip realigns adjacent antiferromagnetic frames. N_down is even.
    s=(-1.)**b
    for k in ['e','e0','eta']:e[k]=e[k]*s
    a=d['Phi']
    v=np.vstack([a[i],a[i+L]*s])
    l,w,r=np.linalg.svd(v.T@a)
    q=l@r
    assert np.linalg.slogdet(q)[0]==1
    e['Phi']=v@q
    g=d['bPhi'][0]
    e['bPhi']=(np.vstack([g[i],g[i+L]*s])@q)[None]
    coef=d['coef'].reshape(int(d['ncl']),-1)
    e['coef']=coef[d['ycl'][i[:8]]].ravel()
    return e

def blend(d,p):
    u=shifted(d,0);v=shifted(d,1);w=shifted(d,-1)
    e={k:(1-p)*u[k]+.5*p*(v[k]+w[k]) for k in u}
    return copy(d,e)
def copy(d,e):
    L=int(d['L'])
    return dict(d,**e,ncl=np.array(8),ycl=(np.arange(L)%8).astype(np.int32))

def generate(ly):
    z=np.load('runs.npz')
    d=load(ly)
    t=time.time()
    X=z[f'{ly}_735_x_X'][::4,1:3]
    for b in [-1,0,1]:
        q=State(copy(d,shifted(d,b))).val(X,False)
        # Avoid using a negative index in the independent parity routine.
        ref=State(d).shift(X,b%(ly),False)
        print('gauge check',ly,b,abs(q-ref).max(),flush=True)
        assert abs(q-ref).max()<1.e-8
    save={}
    for p in [.125,-.125]:
        st=State(blend(d,p))
        for seed in (701,735,791,933):
            k=f'{ly}_{seed}_'
            if seed==933:
                src=np.load(k+'freshstarts.npz')
                X,rows,m=[src[s] for s in ['X','rows','m']]
            else:
                X,rows,m=[z[k+s] for s in ['x_X','edge_rows','edge_m']]
            y,m0=hop(X[rows,np.arange(X.shape[1])],d['nn'],seed+10000)
            assert np.array_equal(m,m0)
            pos=np.concatenate([X,y])
            o=np.stack([st.shift(pos,b,False)[...,:2] for b in range(8 if ly==16 else 1)],-2)
            save[f'{seed}_{p}']=o
            print(ly,seed,p,time.time()-t,flush=True)
        np.savez_compressed(f'blur{ly}',**save)
if __name__=='__main__':
    for ly in (32,16):generate(ly)
