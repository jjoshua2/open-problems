# SPDX-License-Identifier: Apache-2.0
"""Re-use a deterministic quarter of the small-system archived configurations."""
import ctypes as ct
from pathlib import Path
import time
import numpy as np
from common import fields,features,dims,seedpar,square
from transport import energy,tbl

cases=['21_P_21_0_75','37_P_37_0_40','37_P_37_0_75','fresh37_P_37_0_40','fresh37_P_37_0_75']
tau50=np.pi*26*50**2/(-2*square)
def potential(x,L,tau):
    count,N,_=x.shape
    assert x.flags.c_contiguous and x.dtype==np.float64
    fun=ct.CDLL('./radial.so').potentials
    fun.restype=None
    fun.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p,ct.c_void_p]
    f=np.zeros((count,3))
    b=np.zeros((count,3,2*N))
    fun(count,N,tbl.ctypes.data,x.ctypes.data,L/(2*np.sqrt(tau)),f.ctypes.data,b.ctypes.data)
    return f/L,b.transpose(0,2,1)/L
def batch(s,row,check,profile=False):
    n,rs,L=dims(s)
    x=row[:,2:2+n*2].copy().reshape(-1,n,2)
    u=row[:,2+n*2:].copy()
    e=row[:,0]
    t=tau50*(rs/50)**1.5
    p,G=potential(x,L,t)
    if check:
        np.testing.assert_allclose(p[:,0],energy(x,L)*n,atol=1e-10,rtol=0)
        z=np.random.default_rng(52).normal(size=x.shape)
        z/=np.linalg.norm(z)
        h=2.e-6
        fd=(potential(x+h*z,L,t)[0]-potential(x-h*z,L,t)[0])/(2*h)
        np.testing.assert_allclose(fd,np.einsum('nj,njk->nk',z.reshape(len(x),-1),G),rtol=1.e-5,atol=1.e-7)
    y=x.copy()
    v=u.copy()
    delta=-np.sum(u*u,axis=1)
    log=np.zeros(len(x))
    for j in range(8):
        f,b,g,H,D=fields(y,v,n/26)
        if j==0:
            F,B=features(f,b,g,H,n/26,np.sqrt(rs/50))
            q=F[:,-1]
            dq=B[:,:,-1]
            np.testing.assert_allclose(q,-L**2*np.sum(g*g,axis=1)/(2*t),atol=1.e-12)
            fitted=F@seedpar
            # Same softened potential for the time control to isolate its coefficients.
            A=np.column_stack([fitted, q-t*p[:,2],q-t*p[:,0],q*(t/tau50)-tau50*p[:,2],
                               -t*p[:,2],q-t*p[:,1]])
            T=np.stack([B@seedpar,dq-t*G[:,:,2],dq-t*G[:,:,0],dq*(t/tau50)-tau50*G[:,:,2],
                        -t*G[:,:,2],dq-t*G[:,:,1]],axis=2)
            if profile:
                # Store the complete energy polynomial in multipliers on P and Q.
                A=np.column_stack([-t*p[:,2],q])
                T=np.stack([-t*G[:,:,2],dq],axis=2)
            lin=np.einsum('ni,nij->nj',u,T)
            R=np.concatenate([u[:,:,None],T],axis=2)
        J=np.eye(2*n)+H/8
        sign,ld=np.linalg.slogdet(J)
        assert np.all(sign==1)
        inv=np.linalg.inv(J)
        R=inv@R
        v=(J@v[...,None])[...,0]
        delta-=np.einsum('nij,nij->n',inv,D)/8
        log+=ld
        y+=g.reshape(x.shape)/8
    if profile:
        r,U=R[:,:,0],R[:,:,1:]
        scale=1.e6/(2*n*L**2)
        e0=e+scale*(delta+np.sum(r*r,axis=1))+1.e6*(energy(y,L)-energy(x,L))
        linear=2*scale*(np.einsum('ni,nij->nj',r,U)-lin)
        K=scale*(U.transpose(0,2,1)@U)
        return np.column_stack([log,e0,A,linear,K[:,0,0],2*K[:,0,1],K[:,1,1]])
    norm=np.sum((R[:,:,0:1]+R[:,:,1:])**2,axis=1)
    E=e[:,None]+1.e6*((delta[:,None]+norm-2*lin)/(2*n*L**2)+(energy(y,L)-energy(x,L))[:,None])
    return np.column_stack([e,fitted-q,p[:,2],log[:,None]+2*A,E])
if __name__=='__main__':
    start=time.process_time()
    import sys
    profile='--profile' in sys.argv
    folder=Path('profile' if profile else 'series')
    folder.mkdir(exist_ok=True)
    for label in cases:
        fresh=label.startswith('fresh')
        s=label.removeprefix('fresh')
        d=np.load(f'data/{label}.npz')
        if profile:
            rows=d['rows'][:,2::8]
            parts=[batch(s,a,i==0,True) for i,a in enumerate(np.array_split(rows.reshape(-1,rows.shape[-1]),40))]
            z=np.vstack(parts).reshape(32,40,9)
            assert np.isfinite(z).all()
            from profile_time import evaluate
            test=batch(s,rows[0,:8].copy(),False)
            np.testing.assert_allclose(evaluate(z[:1,:8],1.,1.)[0],test[:,[4,10]],rtol=0,atol=1.e-7)
            np.testing.assert_allclose(evaluate(z[:1,:8],1.,0.)[0],test[:,[7,13]],rtol=0,atol=1.e-7)
            np.savez_compressed(folder/f'{label}.npz',poly=z,sha=d['sha'],seed=d['seed'])
            print(label,'profile CPU seconds',round(time.process_time()-start,2),flush=True)
            continue
        rows=d['rows'][:,::4]
        series=np.vstack([batch(s,a,i==0) for i,a in enumerate(np.array_split(rows.reshape(-1,rows.shape[-1]),80))]).reshape(32,80,-1)
        a=np.load('data/'+('repeat_' if fresh else 'series_')+s+'.npz')
        assert int(a['seed'])==int(d['seed']) and str(a['sha'])==str(d['sha'])
        ref=a['fixed'][:,::4] if fresh else a['local1_old'][:,::2]
        np.testing.assert_allclose(series[:,:,[3,9]],ref,rtol=0,atol=1.e-6)
        assert np.isfinite(series).all()
        np.savez_compressed(f'series/{label}.npz',series=series,sha=d['sha'],seed=d['seed'],tau=tau50*(dims(s)[1]/50)**1.5)
        print(label,'total CPU seconds',round(time.process_time()-start,2),flush=True)
