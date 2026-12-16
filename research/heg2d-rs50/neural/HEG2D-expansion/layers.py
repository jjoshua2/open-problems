# SPDX-License-Identifier: Apache-2.0
"""Frozen spacing-scaled wavefunction, estimated from held-out SJB draws."""
from common import *
from transport import energy
import sys
def task(arg):
    label,row=arg
    n,rs,L=dims(label)
    h=1./(8 if n<=74 else 12)
    x=row[:,2:2+2*n].reshape(-1,n,2).copy()
    u=row[:,2+2*n:].copy()
    v=u.copy()
    delta=-np.sum(u*u,axis=1)
    log=np.zeros(len(x))
    y=x.copy()
    for j in range(round(1/h)):
        f,b,g,H,D=fields(y,v,n/26)
        if j==0:
            F,B=features(f,b,g,H,n/26,np.sqrt(rs/50))
            r=u+B@seedpar
            delta-=2*np.sum((B@seedpar)*u,axis=1)
            log+=2*(F@seedpar)
        A=np.eye(2*n)+h*H
        sign,ld=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=(inv@r[...,None])[...,0]
        v=(A@v[...,None])[...,0]
        log+=ld
        delta-=h*np.einsum('nij,nij->n',inv,D)
        y+=h*g.reshape(x.shape)
    el=row[:,0]+1.e6*((delta+np.sum(r*r,axis=1))/(2*n*L**2)+energy(y,L)-energy(x,L))
    return np.column_stack([log,el])
if __name__=='__main__':
    start=time.time()
    with ProcessPoolExecutor(3) as pool:
        pending=sys.argv[1:]
        while pending:
            ready=[s for s in pending if Path(f'metrics/draw_{s}.npz').exists()]
            if not ready:
                time.sleep(2)
                continue
            s=ready[0]
            pending.remove(s)
            z=np.load(f'metrics/draw_{s}.npz')
            rows=z['rows']
            base=rows[:,:,0]
            stride=2 if dims(s)[0]<=74 else 4
            inp=rows[:,::stride].reshape(-1,rows.shape[-1])
            out=np.vstack(list(pool.map(task,[(s,r) for r in np.array_split(inp,len(inp)//16)]))).reshape(32,-1,2)
            assert np.isfinite(out).all()
            np.savez_compressed(f'metrics/{s}.npz',base=base,layer=out,stride=stride,seed=z['seed'],sha=z['sha'],rates=z['rates'],x=rows[:8,0,2:2+2*dims(s)[0]])
            w=np.exp(out[:,:,0]-out[:,:,0].max())
            print(s,round(base.mean(),3),round((out[:,:,1]*w).sum()/w.sum()-base[:,::stride].mean(),3),round(w.mean()**2/(w*w).mean(),3),time.time()-start,flush=True)
