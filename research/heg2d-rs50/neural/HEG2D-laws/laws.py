# SPDX-License-Identifier: Apache-2.0
"""Compare propagator-inspired amplitudes along a frozen discrete coordinate map."""
import ctypes as ct
import time,sys,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from grid import L,table,energy
from trail import par,fields,square,DEN,dot
from scipy.special import softmax

out=Path('laws')
dev=[646311,646312,646313,646314]
test=[647011,647012,647113,647114]
tau=-L**2/(2*square)
lib=ct.CDLL(str((out/'laws.so').resolve()))
slope=lib.slope
slope.argtypes=[ct.c_int]+[ct.c_void_p]*4
pot=lib.potentials
pot.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p,ct.c_void_p]
slope.restype=pot.restype=None

def potential(x):
    x=np.ascontiguousarray(x,dtype=float)
    n=len(x)
    assert x.shape==(n,26,2)
    f=np.zeros((n,3))
    g=np.zeros((n,3,52))
    pot(n,table.ctypes.data,x.ctypes.data,L/(2*np.sqrt(tau)),f.ctypes.data,g.ctypes.data)
    return -tau/L*f,-tau/L*g.transpose(0,2,1)

def jacobian_grad(x,inv):
    x=np.ascontiguousarray(x,dtype=float)
    inv=np.ascontiguousarray(inv,dtype=float)
    assert x.shape==(len(x),26,2) and inv.shape==(len(x),52,52)
    grad=np.zeros((len(x),52))
    slope(len(x),*(r.ctypes.data for r in (x,par,inv,grad)))
    return grad

def metrics(row,h=.2,keep=(5,6,7,8,9,10,12)):
    x,u,v,e,w,log=row
    x0=x.copy()
    m=len(x)
    # P0, Q0, three input potentials, -log(J)/2, integrated Q,
    # chord cost, three output potentials, initial divergence cost.
    F=np.zeros((m,12))
    R=np.zeros((m,52,13))
    R[:,:,0]=u
    lin=np.zeros_like(F)
    change=-dot(u,u)
    back=np.broadcast_to(np.eye(52),(m,52,52))
    def add(i,f,b):
        sl=slice(i,i+f.shape[1])
        F[:,sl]+=f
        lin[:,sl]-=(v[:,None]@b)[:,0]
        R[:,:,i+1:1+sl.stop]+=b
    for j in range(max(keep)):
        g,H,D,f,b=fields(x,v)
        if not j:
            add(0,f,b)
            add(2,*potential(x))
            tr=-.5*np.trace(H,axis1=1,axis2=2)
            add(11,tr[:,None],-.5*jacobian_grad(x,back)[:,:,None])
        A=np.eye(52)+h*H
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        dl=h*jacobian_grad(x,inv)
        direct=h*np.einsum('nij,nij->n',inv,D)
        np.testing.assert_allclose(dot(dl,v),direct,rtol=1.e-9,atol=1.e-9)
        add(5,-.5*l[:,None],-.5*dl[:,:,None])
        add(6,h*f[:,1:],h*b[:,:,1:])
        R=inv@R
        back=inv@back
        v=(A@v[...,None])[...,0]
        change-=direct
        log=log+l
        x=x+h*g.reshape(x.shape)
        if j+1 not in keep:continue
        t=(j+1)*h
        d=(x-x0).reshape(m,52)
        db=2*square/t*(d-(back@d[...,None])[...,0])
        add(7,(square/t*dot(d,d))[:,None],db[:,:,None])
        add(8,*potential(x))
        Gram=R.transpose(0,2,1)@R
        E=e+1e6*((change+Gram[:,0,0])/DEN+energy(x)-w)
        yield j+1,np.column_stack([log,E,2*F,2e6/DEN*(lin+Gram[:,0,1:]),1e6/DEN*Gram[:,1:,1:].reshape(m,-1)])
        F[:,7:11]=0
        lin[:,7:11]=0
        R[:,:,8:12]=0

def methods(n):
    t=n*.2
    P,Q,V,S,W,J,I,C,U,B,Z,T=np.eye(12)
    a=t*(P+Q)
    return dict(repeat=a,bare=t*(V+Q),smooth=t*(S+Q),wide=t*(W+Q),
                end=t*(B+Q),symmetric=t*((S+B)/2+Q),
                chord=t*P+C,integral=t*P+I,volume=J,
                determinant=a+J,primitive=t*B+C+J,trace=t*(B+Q+T),
                midpoint=t*(S+B)/2+C+J,free=t*B+C,
                integrated=t*S+I,decoupled=t*S,opposite=t*(S-Q))

def evaluate(z,a):
    log=z[:,0]+z[:,2:14]@a
    E=z[:,1]+z[:,14:26]@a+z[:,26:]@np.outer(a,a).ravel()
    return np.column_stack([log,E]).reshape(24,400,2)

def job(args):
    s,i=args
    base=Path('path') if s in dev else out
    with np.load(base/f'phys{s}.npz') as d:
        row=tuple(d[k][i:i+400] for k in ['x','u','v','e','w','log'])
    data={'base':np.column_stack([row[5],row[3]])}
    for n,z in metrics(row):
        data[str(n)]=z
    return data

def run(pool,s):
    start=time.time()
    if s in test:
        while not (out/f'phys{s}.npz').exists():time.sleep(2)
        time.sleep(1)
    batches=list(pool.map(job,[(s,i) for i in range(0,9600,400)]))
    base=np.concatenate([b['base'] for b in batches]).reshape(24,400,2)
    data=dict(base=base)
    for k in list(batches[0])[1:]:
        n=int(k)
        z=np.concatenate([b[k] for b in batches])
        if n in (5,8):np.save(out/f'metric{s}_{k}.npy',z)
        for key,a in methods(n).items():
            if n not in (5,8) and key not in ('repeat','smooth','wide','bare','symmetric','primitive','chord'):continue
            data[f'{key}{n}']=evaluate(z,a)
        if n==5:
            p,q,r=z[:,2:5].T/2
            print(s,'tau',tau,'corr',np.corrcoef(p,r)[0,1],'scale',p.std()/r.std(),flush=True)
    if s in dev:
        hist=np.load(f'path/long{s}.npz')
        for n in (5,6):
            np.testing.assert_allclose(data[f'repeat{n}'],hist[f'full{n}'],atol=1.e-7,rtol=0)
    else:
        y=data['repeat5'][:,:,0]
        err=y if s in test[:2] else np.logaddexp(base[:,:,0],y+25.57)
        print('log density error',s,abs(err).max(),flush=True)
        assert np.max(abs(err))<1.e-9
    assert all(np.isfinite(y).all() for y in data.values())
    np.savez_compressed(out/f'arms{s}.npz',**data)
    print('done',s,time.time()-start,flush=True)

if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        for s in dev+test:run(pool,s)
