"""A small independent log-psi and derivative check before sampling FCC states."""
from pathlib import Path

import jax
import numpy as np

from engine import Engine
import state


def check(n, up, rs):
    jax.config.update("jax_enable_x64", True)
    inst = dict(model="HEG3D", lattice="fcc", n_sites=n, boundary="P",
                params=dict(N_up=up, N_dn=n-up, rs=rs, twist="Gamma"))
    path = Path(__file__).resolve().parents[1]/"states"/f"fcc_{n}_P_{up}_{n-up}_{rs}"/"params.npz"
    with np.load(path, allow_pickle=False) as data:
        p = dict(data)
    ref = Engine(inst, p, "double")
    rng = np.random.default_rng(62942)
    x = (rng.random((4,n,3))*ref.cell.box*rs).reshape(4,-1)
    apply = state.build(inst)

    def total(y):
        sg, logs = apply(p,y)
        return logs.sum(), (sg,logs)

    (_, (sign, logs)), gradient = jax.jit(jax.value_and_grad(total,has_aux=True))(x)
    assert np.isfinite(logs).all() and (abs(sign)==1).all()
    assert np.isfinite(gradient).all()
    for kind,eng in [("double",ref),("float",Engine(inst,p,"float"))]:
        la,sg,g,_ = eng.run(p,x,1)
        plain,ps,_,_ = eng.run(p,x)
        e,ll,ss,lap,g2 = eng.energy(p,x)
        assert np.isfinite([e,lap,g2]).all()
        for value in (la,plain,ll):
            np.testing.assert_allclose(value,logs,rtol=0,atol=1e-6)
        for phase in (sg,ps,ss):
            np.testing.assert_array_equal(phase,sign)
        np.testing.assert_allclose(g,gradient,rtol=1e-7,atol=1e-7)
        print(f"{n} {kind}, max log gap {max(abs(la-logs)):.4g}, "
              f"max gradient gap {np.max(abs(g-gradient)):.4g}",flush=True)


def test_mixed():
    check(136,85,30)


if __name__=="__main__":
    test_mixed()
    check(181,181,50)
