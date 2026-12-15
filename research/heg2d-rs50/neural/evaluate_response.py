# SPDX-License-Identifier: Apache-2.0
"""Independent comparison of the two-shell map, scalar control and fitted response."""
import json
import sys
import numpy as np
from fit_modes import digest, OUT
from spin_response import ROOT, DEN, basis, freq
from response_test import matrix, motion
from move import potential


def evaluate(y,g,d):
    coeff,t = d[:8],d[8:]
    assert abs(t)@freq < .25
    f,df,l = basis(y)
    dg = df@coeff
    h = g+dg
    a = matrix(y,t)
    sign,log = np.linalg.slogdet(a)
    assert (sign==1).all()
    u = np.linalg.solve(a.transpose(0,2,1),h[...,None])[...,0]
    def dlog(vector):
        v = vector.reshape(y.shape)
        eps = 1.e-5/np.maximum(1.,abs(v).max(axis=(1,2),keepdims=True))
        plus,minus = [np.linalg.slogdet(matrix(y+s*eps*v,t))[1] for s in (1,-1)]
        return (plus-minus)/(2*eps.ravel())
    geom = ((u-h)*(u+h)).sum(1)/DEN+potential(y+motion(y,t))-potential(y)
    local = geom-(l@coeff+(dg*(2*g+dg)).sum(1)+dlog(h))/DEN
    ibp = geom+((dg*dg).sum(1)-dlog(g))/DEN
    return np.column_stack([log+2*f@coeff,local,ibp])


def run(seed):
    fit = json.loads((ROOT/"fit.json").read_text())
    b, = [int(b) for b,group in fit["test"].items() if seed in group]
    p = OUT/f"samples_{seed}.npz"
    ref = json.loads((OUT/f"lowfit_{b}.json").read_text())["models"]["spin"]
    with np.load(p) as z:
        assert int(z["base"])==b and int(z["seed"])==seed and str(z["sha256"])==ref["sha256"]
        x,g,e = z["positions"].reshape(-1,26,2),z["gradient"].reshape(-1,52),z["energy"]
        data = dict(base=e,sha256=digest(p),rates=z["rates"],seed=seed,checkpoint=ref["sha256"])
    assert e.shape==(24,400)
    for name,model in fit["models"].items():
        d = np.array(model["params"])
        vals = [evaluate(x[i:i+64],g[i:i+64],d) for i in range(0,len(x),64)]
        data[name] = np.vstack(vals).reshape(*e.shape,3)
        assert np.isfinite(data[name]).all()
    np.testing.assert_allclose(data["previous"][:,:,1],data["previous"][:,:,2],rtol=0,atol=1e-14)
    np.savez_compressed(ROOT/f"test_{seed}.npz",**data)


if __name__=="__main__":
    run(int(sys.argv[1]))
