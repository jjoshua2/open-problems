# SPDX-License-Identifier: Apache-2.0
"""Explore the fixed-output imaginary-time derivative under projected drift."""
from scale_balance import *
def compare(row,c):
    x,u,v,e,w,log=row
    par[:6]=c*q0
    h=1./11
    assert h*bound(np.r_[par[:6],np.zeros(6)])<.80
    r=np.zeros((len(x),52,2))
    delta=-dot(u,u)
    for j in range(11):
        g,H,D,f,b=fields(x,v)
        if j==0:
            W,M=potential(x)
            F=W[:,2]+f[:,1]
            B=M[:,:,2]+b[:,:,1]
            r[:,:,0]=u+B
            lin=dot(B,v)
            T=-.5*np.trace(H,axis1=1,axis2=2)/c
            R=-.5*jacobian_grad(x,np.broadcast_to(np.eye(52),H.shape))/c
            r[:,:,1]=R
            tr=dot(R,v)
        A=np.eye(52)+h*H
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        x=x+h*g.reshape(x.shape)
        delta-=h*np.einsum('nij,nij->n',inv,D)
        log=log+l
    energy_change=energy(x)-w
    for a in (0.,.5,1.):
        grad=r[:,:,0]+a*r[:,:,1]
        val=e+1.e6*((delta-2*(lin+a*tr)+dot(grad,grad))/DEN+energy_change)
        yield f'c{round(100*c)}t{round(10*a)}',np.column_stack([log+2*(F+a*T),val])

def task(arg):
    s,i=arg
    with np.load(out/f'phys{s}.npz') as d:
        row=tuple(d[k][i:i+400] for k in ['x','u','v','e','w','log'])
    return {k:y for c in (.5,1.,1.5,1.75,2.) for k,y in compare(row,c)}
if __name__=='__main__':
    start=time.time()
    with ProcessPoolExecutor(4) as pool:
        for s in test:
            while not (out/f'phys{s}.npz').exists():time.sleep(2)
            batches=list(pool.map(task,[(s,i) for i in range(0,9600,400)]))
            d={k:np.concatenate([b[k] for b in batches]).reshape(24,400,2) for k in batches[0]}
            np.savez_compressed(out/f'trace{s}.npz',**d)
            print(s,time.time()-start,flush=True)
