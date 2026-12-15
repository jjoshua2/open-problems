# SPDX-License-Identifier: Apache-2.0
"""Push physical coordinates and kinetic terms through the frozen compact state."""
from eval_coupled import *
folder=Path('order')
def push(row):
    info=config('compressed')
    a=np.array(info['pars']['motion']['a'])
    p=np.array(info['p'])/3
    x,u,v,e,w,log=row
    U,g,h,d=fields(x,v)
    F,G=amplitudes(U,g,h)
    F[:,:M]-=2*np.pi-13.
    b=np.einsum('npi,p->ni',G,a)
    r=u+b
    delta=-(u*u+2*v*b).sum(1)
    log=log+2*F@a
    for i in range(3):
        if i==0:move,A,D=[np.tensordot(p,z,axes=(0,1)) for z in (g,h,d)]
        else:move,A,D=stepkernel(x,v,p)
        A+=np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=(inv@r[...,None])[...,0]
        v=(A@v[...,None])[...,0]
        x+=move.reshape(x.shape)
        log+=l
        delta-=(inv*D).sum((1,2))
    W=energy(x)
    E=e+1e6*((delta+(r*r).sum(1))/DEN+W-w)
    return x,r,v,E,W,log
def job(t):
    s,i=t
    return parts(block(get(s),slice(i,i+1200)),push,32)
def run(seeds):
    with ProcessPoolExecutor(7) as pool:
        jobs=pool.map(job,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            row=tuple(map(np.concatenate,zip(*(next(jobs) for _ in range(8)))))
            ref=np.load(here/f'compressed_{s}.npz')['motion']
            np.testing.assert_allclose(np.c_[row[5],row[3]],ref.reshape(-1,2),atol=1e-7,rtol=0)
            np.savez(folder/f'phys{s}.npz',**dict(zip(['x','u','v','e','w','log'],row)))
            print(s,flush=True)
if __name__=='__main__':run(confirm+fresh)
