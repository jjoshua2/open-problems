# SPDX-License-Identifier: Apache-2.0
"""Short-range regularization and a force-squared diagnostic on identical nodes."""
from laws import *
from replay_triads import pair,combine

def softened(x,m):
    x=np.ascontiguousarray(x)
    n=len(x)
    f=np.zeros((n,3));g=np.zeros((n,3,52))
    pot(n,table.ctypes.data,x.ctypes.data,L/(m*np.sqrt(tau)),f.ctypes.data,g.ctypes.data)
    return -tau/L*f[:,1:],-tau/L*g[:,1:].transpose(0,2,1)

def corrections(x):
    rows=[softened(x,k) for k in (2,3,4,5,6)]
    f,b=rows[0][0][:,1],rows[0][1][:,:,1]
    # V and coordinates in atomic units. b = -tau L grad V.
    d=b.reshape(x.shape)*1.e-7
    hv=(softened(x+d,2)[1][:,:,1]-softened(x-d,2)[1][:,:,1])/(2.e-7)
    fac=-tau/(24*L**2)
    y=np.stack([r[0][:,1] for r in rows],1)
    q=np.stack([r[1][:,:,1] for r in rows],2)
    return np.column_stack([y,f+fac*dot(b,b)]),np.concatenate([q,(b+2*fac*hv)[:,:,None]],2)

def job(arg):
    s,i=arg
    with np.load((out if s in test else Path('path'))/f'phys{s}.npz') as d:
        x,u,v,e,w,log=tuple(d[k][i:i+400] for k in ['x','u','v','e','w','log'])
    result={}
    delta=-dot(u,u)
    for j in range(8):
        g,H,D,f,b=fields(x,v)
        if not j:
            F,G=corrections(x)
            F+=f[:,1:]
            G+=b[:,:,1:]
            lin=(v[:,None]@G)[:,0]
        A=np.eye(52)+.2*H
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        G=inv@G
        u=(inv@u[...,None])[...,0]
        v=(A@v[...,None])[...,0]
        x=x+.2*g.reshape(x.shape)
        log=log+l
        delta-=.2*np.einsum('nij,nij->n',inv,D)
        if j+1 in (5,8):
            t=(j+1)*.2
            r=u[:,:,None]+G*t
            E=e[:,None]+1.e6*((delta[:,None]-2*t*lin+(r*r).sum(1))/DEN+(energy(x)-w)[:,None])
            for a,k in enumerate(['4','6','8','10','12','force']):
                # The force coefficient above corresponds to tau. Here t scales the whole rate.
                result[f'core{k}_{j+1}']=np.column_stack([log+2*t*F[:,a],E[:,a]])
    return result

if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        for s in dev+test:
            while not (out/f'arms{s}.npz').exists():time.sleep(2)
            blocks=list(pool.map(job,[(s,i) for i in range(0,9600,400)]))
            d={k:np.concatenate([b[k] for b in blocks]).reshape(24,400,2) for k in blocks[0]}
            old=dict(np.load(out/f'arms{s}.npz'))
            for n in (5,8):
                np.testing.assert_allclose(d[f'core4_{n}'],old[f'wide{n}'],rtol=0,atol=1.e-7)
            np.savez_compressed(out/f'core{s}.npz',**d)
            print(s,np.round([pair(y,old['wide'+k[-1]])[0] for k,y in d.items()],4),flush=True)
