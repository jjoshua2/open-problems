# SPDX-License-Identifier: Apache-2.0
"""Check the packaged response states against a forward pairwise map and JAX Hessians."""
import json
from pathlib import Path
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as j
from fit_modes import digest, OUT
from spin_response import ROOT, k, norm, mask, counts, spin, basis, DEN
from modes import L
from response_test import motion
from check_spin_map import base,instance,logpsi
import importlib.util

spec = importlib.util.spec_from_file_location("response_adapter", ROOT/"state.py")
adapter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adapter)
trial = adapter.build(instance)


def forward(v,t):
    y = v.reshape(26,2)
    phase = (y[:,None,:]-y[None,:,:])@j.asarray(k.T)
    signs = j.asarray(spin[:,None]*spin[None,:])
    p = j.asarray(k/norm[:,None])*(j.asarray(mask/counts)@t)[:,None]
    return v+(j.mean(j.sin(phase)*signs[:,:,None],axis=1)@p).ravel()


@jax.jit
def derivatives(params,y):
    t = params["flow"]
    x = forward(y,t)
    a = jax.jacfwd(forward)(y,t)
    g = jax.grad(lambda z:logpsi(base,params,z))(y)
    h = jax.hessian(lambda z:logpsi(base,params,z))(y)
    u = j.linalg.solve(a.T,g)
    d = jax.hessian(lambda z:u@forward(z,t))(y)
    ai = j.linalg.inv(a)
    kin = -(j.trace(ai.T@(h-d)@ai)+u@u)/DEN
    gx = jax.grad(lambda z:logpsi(trial,params,z))(x)
    hx = jax.hessian(lambda z:logpsi(trial,params,z))(x)
    return kin,-(j.trace(hx)+gx@gx)/DEN


def check():
    rng = np.random.default_rng(910431)
    meta = json.loads((ROOT/"checkpoints.json").read_text())
    fit = json.loads((ROOT/"fit.json").read_text())
    rows = []
    for name,info in meta.items():
        path = ROOT/name
        arm,b = path.stem.split("_")
        source = OUT/f"low_spin_{b}.npz"
        assert digest(source)==info["source_sha256"] and digest(path)==info["sha256"]
        old,p = dict(np.load(source)),dict(np.load(path))
        d = np.array(fit["models"][arm]["params"])
        for y in rng.random((3,26,2)):
            x = y+motion(y[None],d[8:])[0]
            perm = x.copy()
            perm[[0,2]] = x[[2,0]]
            wrap = x.copy()
            wrap[15,0] += 1
            sign,log = trial(p,j.asarray(np.stack([x,perm,wrap]).reshape(3,52)*L))
            s,l = base(old,j.asarray(y.reshape(1,52)*L))
            ref = l[0]+basis(y[None])[0][0]@d[:8]
            np.testing.assert_array_equal(sign,[s[0],-s[0],s[0]])
            np.testing.assert_allclose(log,ref,atol=1e-8,rtol=0)
            a,c = derivatives(p,j.asarray(y.ravel()))
            np.testing.assert_allclose(a,c,atol=1e-9,rtol=0)
            rows.append(dict(file=name,log_error=float(max(abs(log-ref))),kinetic_error=float(abs(a-c))))
    print(json.dumps(rows,indent=2,allow_nan=False))


if __name__=="__main__":
    check()
