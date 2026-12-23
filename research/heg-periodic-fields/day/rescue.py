"""Replay the immobile chain and test bounded HMC kicks on the same proposal."""

from plane import Plane, bank, data, np, out
from sample2 import leap

d = data("ferro11")
s = Plane(128, 1, "polar")
x, y = bank("day/ferro11")
j = np.where(np.ptp(y[:, :, 4], axis=1) == 0)[0]
assert j.tolist() == [12]
a = x[j[0], 0]
assert np.array_equal(np.broadcast_to(a, x[j[0]].shape), x[j[0]])
rng = np.random.Generator(np.random.Philox(d["seed"]))
X = (
    s.site
    + rng.normal(size=(16, 128, 2))
    * np.where(np.arange(16) % 2, 0.115, 0.34)[:, None, None]
)
b = X[12]
rng = np.random.default_rng(77455)
r = np.broadcast_to(a, (128, 128, 2)).copy()
v = rng.normal(size=(128, 256))
z = s.ev(r)
rows = dict(
    chain=12, initial=np.max(abs(a - b)), maxAbsGradient=abs(z[0, 5:]).max(), count=128
)
for orig in [True, False]:
    s.original = orig
    f, g, h = leap(s, r, v, z, d["step"], d["leaps"])
    logr = 2 * (h[:, 0] - z[:, 0]) + 0.5 * ((v * v - g * g).sum(1))
    back, p, _ = leap(s, f, g, h, d["step"], d["leaps"])
    rows["old" if orig else "fixed"] = dict(
        accept=np.exp(np.minimum(0, logr)).mean(),
        logRange=np.quantile(logr, [0, 0.5, 1]),
        reversal=max(abs(back - r).max(), abs(p - v).max()),
    )
print(rows)
out("stuck", rows)
