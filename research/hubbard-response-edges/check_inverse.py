"""Independent bare determinants against the two-output host in three calling modes."""
import numpy as np
from sampler import State,load
from inverse import basis
from inverse_data import base
from check_two import build,parse,connected
from pack_inverse import BETA,GAMMA
from direct_draw import weights
from direct_stats import combine
from edges import hop

def test(ly,single=False):
    label='ratio_single32' if single else f'ratio{ly}'
    host=build(label)
    w=np.ones(1) if single else weights(ly)
    st=State(load(ly));bare=base(ly)
    with np.load(f'direct{ly}_part0.npz') as z:
        p=z['X'][::8,:4].reshape(-1,6*ly)
    joint=np.vstack([connected(x,st.d)[0][1:25] for x in p[:4]])
    chain=[p[:4]]
    for i in range(15):
        chain.append(hop(chain[-1],st.d['nn'],573+i)[0])
    allx=np.vstack([p,joint,*chain])
    def ref(obj):return np.stack([obj.shift(allx,j,False) for j in range(len(w))],1)
    o,b=ref(st),ref(bare)
    v=np.exp(b[...,0]-o[...,0])*b[...,1]*o[...,1]
    l,s,_=combine(o,w)
    delta=basis(o,v,ly,False)@[BETA,GAMMA]
    assert np.max(abs(delta))<=.5*abs(BETA)+abs(GAMMA)
    z=l+np.log1p(delta)+1j*np.where(s<0,np.pi,0.)
    test=np.concatenate([host(parse(x)) for x in [*np.split(p,4),joint,*chain]])
    single=np.concatenate([host(parse(x[None])) for x in p[:8]])
    errors=abs(test-z)
    err=[max(errors[:len(p)]),max(errors[len(p):len(p)+len(joint)]),max(errors[-64:]),max(abs(single-z[:8]))]
    print(label,'rows',len(test),'batch, connected, chain, singleton errors',*map(float,err),flush=True)
    assert max(err)<1.e-7
    np.savez(label+'_ref.npz',x=parse(allx),logpsi=z)
if __name__=='__main__':
    for n in (16,32):test(n)
    test(32,True)
