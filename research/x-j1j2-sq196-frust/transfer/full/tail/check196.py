"""Compare every proposed path against dense recomputation on the archived 196-site state.

Run in transfer/entry with the new verifier on PYTHONPATH.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
from qrec_verify import guided as G, hamiltonians as H, score as S, external as X


def study():
    inst = json.loads(Path("instance.json").read_text())
    system = H.build(inst)
    samplers = [S.spin_sampler(system, 4, 16), S.second_sampler(system, inst, spin_chains=64)]
    engine = G.load_engine()
    host, *_ = X._c_host("square.so", "square.dat")
    f = np.load("state.npz")["f"]
    rng = np.random.default_rng(394201)
    random = np.where(rng.random((64, 196)).argsort(axis=1)<98, 1, -1)
    cases = {"nodes": np.load("nodes.npz")["x"], "controls": np.load("ref-57013.npz")["x"], "random":random}
    out = {}
    for group, states in cases.items():
        x = np.ascontiguousarray(states, np.int8)
        lp = host(x)
        if group != "random":
            ref = np.load(("nodes" if group=="nodes" else "ref-57013")+".npz")["logpsi"]
            np.testing.assert_allclose(lp, ref, rtol=0, atol=1.e-7)
        u = np.where(x==1)[1].reshape(len(x),98)
        d = np.where(x==-1)[1].reshape(len(x),98)
        cond = np.linalg.cond(f[u[:,:,None],d[:,None,:]])
        # Test each hard start in multiple directions and temperatures.
        y = np.tile(x, (16 if group=="nodes" else 1, 1))
        group_results = []
        for sampler in samplers:
            for temp in (1., .03):
                edges = np.asarray(sampler.rule.clusters)
                b = np.full(len(y), temp)
                seeds = rng.bit_generator.random_raw(len(y))
                a, fast = G.propose(engine, edges, f, y, b, seeds)
                c, dense = G.propose(engine, edges, f, y, b, seeds, 1)
                np.testing.assert_array_equal(a, c)
                np.testing.assert_allclose(fast[:, :2], dense[:, :2], rtol=0, atol=1.e-8)
                assert np.isfinite(host(a)).all()
                group_results.append(dict(graph_edges=len(edges), beta=temp, paths=len(y),
                                          dense_replays=int(fast[:,4].sum()),
                                          max_raw_drift=float(fast[:,5].max()),
                                          max_final_error=float(fast[:,2].max())))
        out[group] = dict(configs=len(x), max_condition=float(cond.max()), runs=group_results)
    return dict(sha256={p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
                        for p in ("state.npz","square.dat","square.so","nodes.npz","ref-57013.npz")},
                seed=394201, results=out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(study(), indent=2, allow_nan=False))
