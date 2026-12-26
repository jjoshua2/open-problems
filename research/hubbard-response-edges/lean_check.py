"""Fresh signed components versus standalone hosts on paths used by measurement."""
import sys
import numpy as np
from check_two import build,parse,connected
from sampler import load
from direct_stats import combine
from direct_draw import weights
from pack_inverse import BETA,GAMMA

def test(ly,name,full=False):
    d=load(ly)
    with np.load(f'bridge{ly}_part0.npz') as f:
        X=f['X'].reshape(-1,6*ly)
        o=f['x'].reshape(-1,8,4)
    w=weights(ly)
    z=o[:,:len(w),:]
    l,s,e=combine(z,w)
    if 'ratio' in name:
        v=w*z[...,1]*np.exp(z[...,0]-l[:,None])
        r=2*(1-s*(v*z[...,3]).sum(1))
        l=l+np.log1p((BETA+GAMMA*r)*r/(1+r*r))
    target=l+1j*np.where(s<0,np.pi,0.)
    np.savez(f'check_{name}.npz',x=parse(X[:256]),logpsi=target[:256])
    if '--refs' in sys.argv:return
    h=build(name)
    err=[]
    # Reuse chain slots, then route a larger batch down the general path.
    for size in [1,8,129,8,1]+([128,129,128] if full else []):
        for start in [0,40,120,40]:
            q=slice(start,start+size)
            a=h(parse(X[q]))
            err.append(abs(a-target[q]).max())
        print(name,'batch',size,'max complex log error',max(err),flush=True)
    assert np.isfinite(err).all() and max(err)<1e-7
    if 'ratio' not in name:
        ee=[]
        for j in [0,13,41,152,286,373,515,572]:
            y,H=connected(X[j],d)
            a=h(parse(y))
            ee.append(abs(H@np.exp(a-a[0])/len(X[j])-e[j]))
        print(name,'connected energies',len(ee),'max error',max(ee),flush=True)
        assert np.isfinite(ee).all() and max(ee)<1e-8
if __name__=='__main__':
    test(int(sys.argv[1]),sys.argv[2],'--full' in sys.argv)
