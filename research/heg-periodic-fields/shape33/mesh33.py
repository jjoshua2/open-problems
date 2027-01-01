# SPDX-License-Identifier: Apache-2.0
"""All ordered closed non-Bragg triangles divided by twelve, grouped by shape."""
from functools import lru_cache
import hashlib
import math

from densities import Basis
from order import geometry
import numpy as np


@lru_cache(maxsize=2)
def mesh(n=128):
    b = Basis(n,cut=1.3,mesh=n)
    L,groups,_,_ = geometry(n)
    np.testing.assert_allclose(b.B,2*np.pi*np.linalg.inv(L.T))
    star = np.vstack((groups['Bragg'],-groups['Bragg']))
    omit = np.linalg.norm(b.q[:,None,:]-star,axis=2).min(1)<1.e-9
    assert omit.sum()==6
    # Exact ratios in the triangular reciprocal basis. Cut at every .1 G.
    # Place ties on the right, except the closed outer edge.
    u,v = (b.g@np.array([[12,2],[8,12]] if n==128 else [[8,0],[0,8]])).T
    r2 = u*u-u*v+v*v
    assert r2.min()>0 and r2.max()*100<=169*n*n
    ratio = np.linalg.norm(b.q,axis=1)/np.linalg.norm(star[0])
    np.testing.assert_allclose(ratio**2,r2/n**2,rtol=0,atol=1.e-13)
    bins = np.array([min(12,math.isqrt(int(100*k))//n) for k in r2])
    index = {tuple(k):i for i,k in enumerate(b.g) if not omit[i]}
    inv = {i:index[tuple(-b.g[i])] for i in index.values()}
    groups = {}
    count = 0
    for a,r in index.items():
        for c,s in index.items():
            k = index.get((-a[0]-c[0],-a[1]-c[1]))
            if k is None:
                continue
            count += 1
            if not r<=s<=k:
                continue
            if (r,s,k)>tuple(sorted((inv[r],inv[s],inv[k]))):
                continue
            tags = tuple(sorted((bins[r],bins[s],bins[k])))
            groups.setdefault(tags,[]).append((r,s,k))
    terms,weights,dims = [],[],[]
    mult = 0
    for i,(tags,rows) in enumerate(sorted(groups.items())):
        dims.append('shape_'+'_'.join(map(str,tags)))
        for a,d,c in rows:
            assert a<c and not omit[[a,d,c]].any()
            assert np.all(b.g[a]+b.g[d]+b.g[c]==0)
            scale = .5 if a==d or d==c else 1.
            terms.append((i,a,d,c))
            weights.append(scale/n**2)
            mult += int(12*scale)
    assert count==mult
    b.term = np.array(terms,dtype=np.int32)
    b.coef = np.array(weights,dtype=np.float64)
    b.names = dims
    b.total = count
    b.bins = bins
    b.omit = omit
    b.tag = hashlib.sha256(b.term.tobytes()+b.coef.tobytes()+str(dims).encode()).hexdigest()
    return b


def merge(base,shape):
    from copy import copy
    assert np.array_equal(base.g,shape.g) and np.array_equal(base.q,shape.q)
    b = copy(base)
    rows = shape.term.copy()
    rows[:,0] += len(base.names)
    b.term = np.vstack((base.term,rows))
    b.coef = np.r_[base.coef,shape.coef]
    b.names = base.names+shape.names
    return b
