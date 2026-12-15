# SPDX-License-Identifier: Apache-2.0
"""Fit a spin-dependent coordinate change on archived VMC samples only."""
import json
from itertools import product
from pathlib import Path
import sys
import numpy as np
from low_shells import SHELLS, TEST, SPLITS, BASES, OUT, digest
from modes import N, DEN
from move import potential

NEW = {310052: (975401, 975402), 685120: (975405, 975406)}
FIT = {b: SPLITS[b]+TEST[b] for b in SPLITS}
HERE = Path("spin-results")
spin = np.repeat([1., -1.], 13)
q = np.array([(a, b) for a, b in product(range(-4, 5), repeat=2)
              if (a > 0 or (a == 0 and b > 0)) and a*a+b*b in SHELLS])
k = 2*np.pi*q
norm = np.linalg.norm(k, axis=1)
mask = (np.sum(q*q, axis=1)[:, None] == SHELLS).astype(float)
counts = mask.sum(0)


def read(base, seed):
    src = OUT/f"samples_{seed}.npz"
    info = json.loads((OUT/f"lowfit_{base}.json").read_text())
    if seed in FIT[base]:
        assert digest(src) == info["samples"][str(seed)]["sha256"]
    else:
        assert seed in NEW[base]
    with np.load(src) as data:
        assert int(data["base"]) == base and int(data["seed"]) == seed
        assert str(data["sha256"]) == BASES[base]
        e, x, g = data["energy"], data["positions"], data["gradient"]
    assert e.shape == (24, 400) and x.shape == g.shape == (*e.shape, 52)
    return e, x.reshape(-1,N,2), g.reshape(-1,52), np.array(info["models"]["spin"]["d"][8:])


def basis(x):
    phase = np.exp(1j*(x@k.T))*spin[None,:,None]/np.sqrt(N)
    rho = phase.sum(1)
    power = abs(rho)**2-1
    f = power@mask
    l = -2*power@((norm**2)[:,None]*mask)
    im = -2*(phase*rho[:,None,:].conj()).imag
    df = np.stack([im@(k[:,j,None]*mask) for j in range(2)],axis=2).reshape(len(x),52,8)
    return f,df,l


def refit(x,g,d):
    f,df,l = basis(x)
    dg = df@d
    return 2*f@d, -((l@d)+(dg*(2*g+dg)).sum(1))/DEN, g+dg


def screen(base,seed):
    e,x,g,d = read(base,seed)
    out = []
    for i in range(0,len(x),200):
        sl = slice(i,i+200)
        f,df,l = basis(x[sl])
        dg = df@d
        grad = g[sl]+dg
        delta = -(l@d+(dg*(2*g[sl]+dg)).sum(1))/DEN
        energy = e.ravel()[sl]+delta
        score = -np.einsum("bij,bi->bj",df,grad)/(2*counts*2*np.pi*np.sqrt(SHELLS))
        out.append(np.column_stack([energy,2*f@d,score,f]))
    a = np.vstack(out)
    np.save(HERE/f"screen_{seed}.npy",a)


def slopes(base):
    data = np.stack([np.load(HERE/f"screen_{s}.npy") for s in FIT[base]]).reshape(-1,400,18)
    w = np.exp(data[:,:,1])
    w /= w.mean()
    e = data[:,:,0]
    e = e-np.mean(w*e)
    o = data[:,:,2:]
    o = o-(w[:,:,None]*o).mean((0,1))
    influence = 2e6*(w*e)[:,:,None]*o
    a = influence.mean(1)
    std = np.sqrt((w[:,:,None]*o**2).mean((0,1)))
    return np.stack([a.mean(0),a.std(0,ddof=1)/np.sqrt(len(a)),std],axis=1)


if __name__ == "__main__":
    if len(sys.argv)>1:
        s = int(sys.argv[1])
        b, = [b for b in FIT if s in FIT[b]]
        screen(b,s)
    else:
        for b in FIT:
            a = slopes(b)
            print(b,np.column_stack([a,a[:,0]/a[:,1]]).round(3))
