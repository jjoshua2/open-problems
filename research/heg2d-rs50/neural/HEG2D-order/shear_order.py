# SPDX-License-Identifier: Apache-2.0
"""Detect and vary the two polarizations of the unstable phonon without pinning a lattice."""
from tensor_order import *
from star_order import new
from itertools import product
def features(x):
    # Translation-covariant demodulation. Both signs of every G cancel the q term.
    q=np.array([2.,1.])
    G=np.array([[3,-4],[5,2],[2,6]])
    G=np.r_[G,-G]
    pol=np.stack([[-1.,2.],q])/np.sqrt(5.)
    coeff=pol@np.linalg.pinv(G)
    F=np.zeros((len(x),2));grad=np.zeros((len(x),2,26,2))
    for swap in range(2):
        for u,v in product([-1,1],repeat=2):
            A=np.diag([u,v])[::1-2*swap]
            k=2*np.pi*np.vstack([G+q,G])@A
            z=np.exp(1j*(x@k.T))/np.sqrt(26)
            r=z.sum(1)
            h=r[:,:6]*r[:,6:].conj()
            a=h@coeff.T
            F+=abs(a)**2/8
            for j in range(2):
                b=a[:,j,None,None].conj()*coeff[j]
                grad[:,j]+=(np.real(1j*z[:,:,:6]*b*r[:,None,6:].conj())@k[:6]
                    -np.real(1j*z[:,:,6:].conj()*b*r[:,None,:6])@k[6:])/4
    return F,grad.reshape(len(x),2,52)
def measure(s):
    d=np.load(root/f'phys{s}.npz')
    F,G=map(np.concatenate,zip(*(features(x) for x in np.array_split(d['x'],80))))
    H=2e6/DEN*(G@(d['u']-d['v'])[:,:,None])[:,:,0]
    Q=1e6/DEN*(G@G.transpose(0,2,1))
    return d['log'],F,d['e'],H,Q
def check():
    x=np.random.default_rng(43).random((2,26,2))
    F,G=features(x)
    v=np.cos(x*34)
    np.testing.assert_allclose(F,features(x[:,:,::-1]*[-1,1]+.17)[0],atol=1e-12)
    np.testing.assert_allclose((features(x+1.e-6*v)[0]-features(x-1.e-6*v)[0])/2.e-6,
         (G@v.reshape(2,52,1))[:,:,0],atol=1e-6)
if __name__=='__main__':
    check()
    with ProcessPoolExecutor(4) as pool:
        data_set=list(pool.map(measure,seeds[:2]+new))
    a={k:fit(data_set[:2],idx,.01) for k,idx in dict(transverse=[0],longitudinal=[1],both=[0,1]).items()}
    (root/'shear.json').write_text(json.dumps({k:v.tolist() for k,v in a.items()},indent=2))
    for s,z in zip(new,data_set[2:]):
        np.savez_compressed(root/f'shear{s}.npz',**{k:eval_at(b,z) for k,b in a.items()})
