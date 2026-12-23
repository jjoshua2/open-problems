"""Turn off the learned scalar blocks at fixed final nodes. Paired finite steps."""

import sys
import time
from joint2 import SCALAR, envelope
from fit2 import estimate
from plane import State, bank, data, np, out


def ablate(key):
    start = time.monotonic()
    d = data(key)
    assert d["valid"] and d["rs"] == 32
    u = envelope(d, d["fit"])
    b = envelope(d, None)
    assert u.domain is None and u.elastic is None
    # Reference retains the optimized determinant, backflow, spin projection and cusp.
    p = b.p.copy()
    b.p[:] = u.p
    b.p[SCALAR] = p[SCALAR]
    x, y = bank("day/" + key)
    fields = []
    remove = []
    for z in x:
        density = u.basis.ev(z, -u.w)
        diff = State.ev(b, z) - State.ev(u, z)
        fields.append(density)
        remove.append(np.c_[diff[:, 0], diff[:, 2], diff[:, 5:]])
    a, h = map(np.concatenate, [fields, remove])
    result = {}
    for name, v in [("dropDensity", a), ("dropLocal", h), ("dropBoth", a + h)]:
        r = estimate(y, v, u.K)
        # E(ablated)-E(full), positive when keeping the term helps.
        r["loss"] = r.pop("gain") * [-1, 1]
        r["pinLoss"] = r.pop("pin") * [-1, 1]
        result[name] = r
        print(key, name, r["loss"], r["ESS"], r["tail"], flush=True)
    out(
        "ablate_" + key,
        dict(source=key, fit=d["fit"], seconds=time.monotonic() - start, **result),
    )


if __name__ == "__main__":
    for k in sys.argv[1:]:
        ablate(k)
