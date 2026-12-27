"""Research-only 3D evaluator of the N=14 beyond-modes entry. Needs its geometry."""
import ctypes
from collections import defaultdict
import numpy as np
from par import build, fill, d, i
import parmodes


class Par51(ctypes.Structure):
    _fields_ = parmodes.Par._fields_ + [('extra', d*6), ('ntri', i), ('tri', i*3*2112), ('weight', d*2112)]


def prepare(inst, params, state):
    assert inst["instance_id"] in ("HEG3D/sc_14_P_7_7_40", "HEG3D/sc_14_P_7_7_60")
    old, _ = parmodes.modes3(None, inst, params)
    p = Par51()
    ctypes.memmove(ctypes.byref(p), ctypes.byref(old), ctypes.sizeof(old))
    fill(p.extra, params["node_ext"])
    q = np.ctypeslib.as_array(p.q)[:p.nq].astype(int)
    m = (q*q).sum(1)
    assert (np.unique(m)[:5] == [1,2,3,4,5]).all()
    weights = defaultdict(float)
    for spin, name, geometry in [(False, "bisp", state._bisp8_geometry),
                                 (True, "bisp_css", state._css6_geometry)]:
        G, keys, a, b, c, orbit, count = geometry(q, m)
        assert len(keys) == len(params[name])
        size = len(G)//2
        assert np.array_equal(G, np.vstack([q[:size], -q[:size]]))
        def index(j):
            return int(j % size + 256*(j >= size))
        for u,v,w,t in zip(a,b,c,orbit):
            tri = [index(u), index(v)+128*spin, index(w)+128*spin]
            # Re[rho rho rho] is invariant under conjugating all three factors.
            if tri[0] >= 256:
                tri = [g ^ 256 for g in tri]
            weights[tuple(sorted(tri))] += params[name][t]/count[t]
    for tri, weight in weights.items():
        if weight != 0.:
            p.tri[p.ntri][:] = tri
            p.weight[p.ntri] = weight
            p.ntri += 1
    return p, build(14, 7, "modes51.cpp")
