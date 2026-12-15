# SPDX-License-Identifier: Apache-2.0
"""Coordinates and kinetic quantities for the frozen all-triads state."""
from evaluate_triads import *
fitseeds=[642817,642818,642819,642820]
valseeds=[642831,642832]
newseeds=[642891,642892]
folder=Path('flow')
def raw(s):
    return Path('flow' if s in newseeds else 'direct')/f'{s}.npz'
def prepare(s):
    a=np.load(raw(s))['a'].reshape(-1,106)
    mode=select(range(len(keys)))
    d=np.load('models.npz')['all'][:,None]
    def chunk(sl):
        e0,lw,y,g=a[sl,0],a[sl,1],a[sl,2:54].reshape(-1,N,2),a[sl,54:]
        A=matrix(y,P[8:])
        f,b,l=transform(y,mode,d)
        l1,e1,h=refit(y,g,P[:8])
        b=b[:,:,0]
        sign,ld=np.linalg.slogdet(A)
        np.testing.assert_allclose(ld+l1+2*f[:,0],lw,rtol=0,atol=1e-11)
        x=y+motion(y,P[8:])
        u=np.linalg.solve(A,(h+b)[...,None])[...,0]
        # Integrated amplitude estimator with remaining integration by parts against h.
        v=(A@h[...,None])[...,0]
        before=potential(x)
        E=(e0+e1+before-potential(y)+((u*u-(h+2*b)*h).sum(1)-direction(y,P[8:],h))/DEN)*1e6
        return x,u,v,E,before
    X,U,V,E,W=map(np.concatenate,zip(*(chunk(slice(i,i+96)) for i in range(0,len(a),96))))
    if s not in newseeds:
        np.testing.assert_allclose(E,np.load(f'direct/v{s}.npz')['all'][:,:,1].ravel(),rtol=0,atol=1.e-6)
    np.savez(folder/f'prep{s}.npz',x=X,u=U,v=V,e=E,w=W)
    print(s,E.mean(),E.std(),flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(prepare,newseeds if 'new' in sys.argv else fitseeds+valseeds))
