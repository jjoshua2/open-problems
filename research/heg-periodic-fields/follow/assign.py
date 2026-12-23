"""Try one-to-one nearest-site assignment in the independence proposal."""

import time

from common import State, bank, np, old, put
from mix import refresh
from run import meanerr
from scipy.optimize import linear_sum_assignment


class Stripe(State):
    def __init__(self, tw, method="assign", keep=0):
        super().__init__(128, tw=tw)
        self.p[:] = old("x128_32_1" + str(tw))["p"]
        self.method = method
        self.keep = keep
        self.inv = np.linalg.inv(self.L)

    def colors(self, x):
        if self.method == "cos":
            return super().colors(x)
        # The assignment depends only on coordinates. Randomized reordering of
        # equal spin labels cannot affect it away from measure-zero ties.
        rank = []
        for X in x:
            f = (X[:, None, :] - self.site) @ self.inv
            v = (f - np.rint(f)) @ self.L
            t = np.einsum("ijd,ijd->ij", v, v)
            _, sites = linear_sum_assignment(t)
            cost = t[np.arange(self.n), sites]
            # Stable ordering within A then B, even for large assignment costs.
            score = np.where(sites < self.m, 1.0, -1.0) * (
                max(100.0, cost.max() + 1) - cost
            )
            rank.append(np.argsort(-score))
        rank = np.stack(rank)
        return rank, (rank[:, : self.m] >= self.m).sum(1)

    def redraw(self, x, rng):
        if self.keep and rng.random() < 0.8:
            return refresh(self, x, rng, self.keep)
        return super().redraw(x, rng)


def compare(tw=0):
    rng = np.random.default_rng(53840 + tw)
    s = Stripe(tw)
    x = bank("L1" + str(tw))[0][:, ::6].reshape(-1, 128, 2)
    ev = s.ev(x)[:, 0]
    k = State.colors(s, x)[1]

    def score(x):
        m = x @ np.linalg.inv(s.unit)
        return (
            abs(np.exp(1j * np.pi * m[:, :, 0]) @ np.repeat([1.0, -1.0], 64)) ** 2
            / 128**2
        )

    stripe = score(x)
    out = []
    for method, keep in [
        ("cos", 0),
        ("cos", 16),
        ("assign", 0),
        ("assign", 4),
        ("assign", 16),
    ]:
        start = time.monotonic()
        s.method = method
        y, q = refresh(s, x, rng, keep)
        t = time.monotonic()
        ell = 2 * (s.ev(y)[:, 0] - ev) + q
        w = np.exp(np.minimum(0, ell))
        l = State.colors(s, y)[1]
        jump = (abs(l - 32) - abs(k - 32)) ** 2

        def stat(z):
            return meanerr(z.reshape(16, -1).mean(1))

        out.append(
            dict(
                method=method,
                keep=keep,
                accept=stat(w),
                jump=stat(w * jump),
                stripeJump=stat(w * (score(y) - stripe) ** 2),
                proposal=t - start,
                seconds=time.monotonic() - start,
            )
        )
        print(out[-1], flush=True)
    put("assign" + str(tw), out)


if __name__ == "__main__":
    compare()
