"""Check independent implementation, translation, exchange, wrapping and saved probes."""
import json
from state import make, params_for, numpy_batch
from forecast import train, test
from theory import Gas, features, np


def audit(item):
    g = Gas(*map(int, item.split("_")))
    instance = dict(model=f"HEG{g.d}D", lattice="sc" if g.d == 3 else "square",
                    params=dict(rs=g.r, N_up=g.u, N_dn=g.n-g.u))
    p = params_for(instance)
    assert np.all(p["base"] == g.p)
    z = np.load(g.path.replace("params", "configs"))
    x = z["x"].reshape(-1, g.d*g.n)
    y = g.draw(x=x/g.r)
    ref = y[:,0] + features(g, x/g.r, True)[:,0,0]
    assert np.allclose(y[:,1], np.cos(z["logpsi"].imag))
    err = abs(ref-z["logpsi"].real).max()
    y = g.draw(x=x/g.r, trial=p["correction"])
    s, v = numpy_batch(instance, p, x)
    assert np.all(s == y[:,1])
    errors = [abs(v-y[:,0]).max()]
    for op in range(3):
        q = x.copy().reshape(-1, g.n, g.d)
        if op == 0:
            q[:,[0,1]] = q[:,[1,0]]
        elif op == 1:
            q[:,0,0] += g.r*g.L
        else:
            q += np.arange(1, g.d+1)*.314*g.r
        sg, val = numpy_batch(instance, p, q)
        assert np.all(sg == (-s if op == 0 else s))
        errors.append(abs(val-v).max())
    assert max([err]+errors) < 1e-8
    return dict(reference=err, cpp=errors[0], exchange=errors[1],
                periodicity=errors[2], translation=errors[3])


if __name__ == "__main__":
    checks = {item:audit(item) for item in test+train}
    print(max(max(v.values()) for v in checks.values()))
    json.dump(checks, open("results/parity.json", "w"), indent=1)
