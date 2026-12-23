"""Energy and kinetic check on the long runs: python kinetic.py OUT.json RUN.npy ...

The kinetic difference is <local kinetic> - <gradient kinetic>, which is zero for a correctly sampled state.
"""
import sys
from native import *

_, _, c = load()


def report(y):
    w = 1 / (c + y[:, :, 3])
    d = y[:, :, 2] - y[:, :, 3]
    e, b = jack(w * y[:, :, 5], w), jack(w * d, w)
    chain = lambda v: (w * v).sum(1) / w.sum(1)
    return dict(chains=len(y), samples=int(d.size), energy=e, kinetic_difference=b, kinetic_difference_in_SE=b[0] / b[1],
                spread_starts=float(chain(d)[::2].mean()), compact_starts=float(chain(d)[1::2].mean()),
                energy_by_chain=chain(y[:, :, 5]).round(3).tolist(), kinetic_difference_by_chain=chain(d).round(2).tolist())


Y = [np.load(f, mmap_mode="r")[:, :, :7].copy() for f in sys.argv[2:]]
out = {f.split("/")[-1]: report(y) for f, y in zip(sys.argv[2:], Y)}
out["all runs"] = {k: v for k, v in report(np.concatenate(Y)).items() if not k.endswith("by_chain")}
Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + "\n")
for k, v in out.items():
    print(f"{k}: energy {v['energy'][0]:.2f} +- {v['energy'][1]:.2f}, kinetic difference "
          f"{v['kinetic_difference'][0]:+.2f} +- {v['kinetic_difference'][1]:.2f}")
