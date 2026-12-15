# SPDX-License-Identifier: Apache-2.0
"""Paired, equal-node comparisons along a frozen six-kernel field."""
from pathlib import Path
import ctypes as ct
import json, time, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from grid import energy
from flow_fit import DEN

root = Path('path')
ref = json.loads(Path('coupled/compressed.json').read_text())
rate = json.loads(Path('order/repeat.json').read_text())['scale']
par = np.array(ref['p'][:6]+ref['pars']['motion']['a'][:6])
square = 4096*ref['pars']['motion']['weight']
fn = ct.CDLL(str((root/'trail.so').resolve())).trail
fn.argtypes = [ct.c_int] + [ct.c_void_p]*8
fn.restype = None
old = [644931,644932,645051,645052,645181,645182]
new = [646311,646312,646313,646314]
def dot(a,b):
    return np.einsum('ni,ni->n',a,b)

def fields(x,v):
    n = len(x)
    x,v = np.ascontiguousarray(x),np.ascontiguousarray(v)
    assert x.dtype == v.dtype == np.float64 and x.shape==(n,26,2) and v.shape==(n,52)
    P,B,g,H,D = [np.zeros((n,*s)) for s in [(),(52,),(52,),(52,52),(52,52)]]
    fn(n,*(a.ctypes.data for a in (x,v,par,P,B,g,H,D)))
    Q = square*dot(g,g)
    C = (2*square*H@g[...,None])[...,0]
    return g,H,D,np.stack([P,Q],1),np.stack([B,C],2)

def trajectory(row,h,stop,keep):
    x,u,v,e,w,log = row
    # Separate three pairs of columns for the initial, integral and endpoint
    # values (six columns) and the original gradient (one column).
    r = np.zeros((len(x),52,7))
    r[:,:,0] = u
    delta = -dot(u,u)
    F = np.zeros((len(x),6))
    lin = np.zeros_like(F)
    for j in range(stop+1):
        g,H,D,f,b = fields(x,v)
        def add(k,z):
            F[:,k:k+2] += z*f
            lin[:,k:k+2] -= z*(v[:,None]@b)[:,0]
            r[:,:,k+1:k+3] += z*b
        if j==0:
            add(0,1.)
        if j in keep:
            add(4,1.)
            G = r.transpose(0,2,1)@r
            E = e+1e6*((delta+G[:,0,0])/DEN+energy(x)-w)
            yield j,np.column_stack([log,E,2*F,2e6/DEN*(lin+G[:,0,1:]),
                                      1e6/DEN*G[:,1:,1:].reshape(len(x),36)])
            F[:,4:] = 0
            lin[:,4:] = 0
            r[:,:,5:] = 0
        if j==stop: break
        add(2,h)
        x = x+h*g.reshape(x.shape)
        A = np.eye(52)+h*H
        sign,l = np.linalg.slogdet(A)
        assert (sign==1).all()
        inv = np.linalg.inv(A)
        r = inv@r
        v = (A@v[...,None])[...,0]
        log = log+l
        delta -= h*np.einsum('nij,nij->n',inv,D)

def eval_at(z,a):
    a = np.asarray(a)
    y = z[:,:2].copy()
    y[:,0] += z[:,2:8]@a
    y[:,1] += z[:,8:14]@a+z[:,14:]@np.outer(a,a).ravel()
    return y.reshape(24,400,2)

def chunk(args):
    s,i = args
    folder = Path('order') if s in old else root
    with np.load(folder/f'phys{s}.npz') as d:
        row = tuple(d[k][i:i+600] for k in ['x','u','v','e','w','log'])
    out = {'base':np.column_stack([row[5],row[3]])}
    for h,n,keep in [(.2,3,[1,2,3]),(.1,6,[2,4,6]),(.05,12,[4,8,12]),(rate/2,2,[2])]:
        for j,z in trajectory(row,h,n,keep):
            name = 'historical' if h==rate/2 else f't{round(10*h*j)}n{j}'
            out[name] = z
    return out

def run(pool,s):
    start = time.time()
    while s in new and not (root/f'phys{s}.npz').exists():
        time.sleep(2)
    if s in new: time.sleep(1)
    blocks = list(pool.map(chunk,[(s,i) for i in range(0,9600,600)]))
    z = {k:np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
    assert all(np.isfinite(y).all() for y in z.values())
    if s in old:
        prev = np.load(f'order/repeat{s}.npz')
        for name,q in [('linear',rate),('reuse',rate**2)]:
            diff = eval_at(z['historical'],[rate,q,0,0,0,0])-prev[name]
            assert abs(diff[:,:,1]).max()<1.e-7
            assert np.ptp(diff[:,:,0])<1.e-9
    np.savez(root/f'metric{s}.npz', **z)
    print(s,time.time()-start,flush=True)

if __name__=='__main__':
    from finite_coupled import bound
    assert bound(np.array(ref['p']))*max(.2,rate/2)<.4
    with ProcessPoolExecutor(4) as pool:
        for s in map(int,sys.argv[1:]): run(pool,s)
