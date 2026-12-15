# SPDX-License-Identifier: Apache-2.0
"""Spin-dependent change of variables for a correlated kinetic-energy estimate."""
import sys
import numpy as np
from spin_flow import N, DEN, k, spin, mask, potential, read, refit, HERE, FIT, NEW

STEP = .0035

# x = y + t (u_1 - 2 u_2), using the first two stars of the square.
K = k[mask[:,:2].sum(1)>0]
freq = np.linalg.norm(K,axis=1)
weight = np.where(freq < 7, 1., -2.) / 2
P = K*(weight/freq)[:,None]
tensor = (P[:,:,None]*K[:,None,:]).reshape(-1,4)
bound = np.dot(abs(weight),freq)


def field(y):
    z = np.exp(1j*(y@K.T))*spin[None,:,None]
    return (z*z.mean(1,keepdims=True).conj()).imag@P


def jac(y,t):
    a = y@K.T
    c = np.cos(a[:,:,None,:]-a[:,None,:,:])
    blocks = ((c@tensor)*(spin[:,None]*spin[None,:])[None,:,:,None])*(t/N)
    matrix = -blocks.reshape(len(y),N,N,2,2).transpose(0,1,3,2,4).reshape(len(y),52,52)
    idx = np.arange(N)*2
    for i in range(2):
        for j in range(2):
            matrix[:,idx+i,idx+j] += blocks.sum(2)[:,:,2*i+j]
    return matrix+np.eye(52)


def change(y,g,t,vy=None):
    # phi(x(y)) = psi(y); A = dx/dy. Reference local energy is for psi.
    assert abs(t)*bound < 1.
    a = jac(y,t)
    sign,log = np.linalg.slogdet(a)
    assert (sign==1).all()
    h = np.linalg.solve(a.transpose(0,2,1),g[...,None])[...,0]
    v = g.reshape(y.shape)
    eps = 1e-5/np.maximum(1.,abs(v).max(axis=(1,2),keepdims=True))
    plus,minus = [np.linalg.slogdet(jac(y+s*eps*v,t))[1] for s in (1,-1)]
    dlog = (plus-minus)/(2*eps.ravel())
    corr = ((h-g)*(h+g)).sum(1)-dlog
    if vy is None:
        vy = potential(y)
    return log,corr/DEN+(potential(y+t*field(y))-vy)


def calc(base,seed,grid,limit=400,control=False):
    e,x,g,d = read(base,seed)
    idx = np.arange(e.size).reshape(e.shape)[:,:limit].ravel()
    e = e[:,:limit]
    out = []
    for sl in np.array_split(idx, (len(idx)+99)//100):
        y = x[sl]
        w,v,h = refit(y,g[sl],d)
        vy = potential(y)
        row = [w,v]
        for t in grid:
            row.extend(change(y,h,t,vy))
        if control:
            row.extend(change(y,g[sl],STEP,vy))
        out.append(np.column_stack(row))
    a = np.vstack(out).reshape(*e.shape,-1)
    data = dict(base=e,spin=a[:,:,:2])
    for i,t in enumerate(grid):
        data[f"flow_{t}"] = a[:,:,:2]+a[:,:,2+2*i:4+2*i]
    if control:
        data["map"] = a[:,:,-2:]
    return data


def mean(e,p):
    w = np.exp(p[:,:,0])
    return np.mean(w*(e+p[:,:,1]))/w.mean()


if __name__ == "__main__":
    s = int(sys.argv[1])
    if any(s in pair for pair in NEW.values()):
        b, = [b for b in NEW if s in NEW[b]]
        a = calc(b,s,[STEP],control=True)
        a["joint"] = a.pop(f"flow_{STEP}")
        assert all(np.isfinite(v).all() for v in a.values())
        np.savez_compressed(HERE/f"test_{s}.npz",**a)
        sys.exit()
    b, = [b for b in FIT if s in FIT[b]]
    grid = [.001,.002,.004]
    a = calc(b,s,grid,100)
    v = mean(a["base"],a["spin"])
    vals = [(mean(a["base"],a[f"flow_{t}"])-v)*1e6 for t in grid]
    print(s,vals,flush=True)
    np.save(HERE/f"pilot_{s}.npy",vals)
