"""Triangular collinear singlet and polarized crystal with final twist specified."""

import json
from pathlib import Path

from assign import Stripe
from common import State, bank, lib, np, old


def out(k, v):
    path = Path(f"day/data/{k}.json")
    tmp = path.with_suffix(".tmp")
    tmp.write_text(
        json.dumps(v, indent=1, default=lambda a: a.tolist(), allow_nan=False) + "\n"
    )
    tmp.replace(path)


def data(k):
    return json.loads(Path("day/data/" + k + ".json").read_text())


class Plane(Stripe):
    def __init__(self, n=64, tw=0, spin="pure", fit=None, fast=True, rs=32):
        assert spin in ("pure", "polar") and n in (64, 128)
        State.__init__(
            self,
            n,
            kind="pure" if spin == "pure" else "fixed",
            rs=rs,
            tw=tw if n == 128 else 0,
        )
        assert tw in (0, 1) and (tw == 0 or n == 128 or spin == "polar")
        self.method = "assign"
        self.keep = 0
        self.inv = np.linalg.inv(self.L)
        self.tw = tw
        self.spin = spin
        self.fit = fit
        if spin == "pure":
            par = old(f"x{n}_32_1{tw}")["p"]
            self.p[:] = par
            if fast:
                lib(self, f"./work/day/fast{n}.so")
        else:
            d = json.loads(Path("competition/data/WCfm32.json").read_text())["history"][
                -1
            ]["p"]
            self.p[:101] = d
            self.p[101] = tw
            self.p[104] = 1
            if n == 128:
                self.p[[39, 72, 98, 99]] *= 2
            self.cell = self.unit.copy()
            lib(self, f"./work/day/polar{n}.so")
        self.p[1:19] *= np.sqrt(rs / 32)
        assert self.p[101] == tw
        self.domain = None
        self.elastic = None
        if fit:
            from densities import Basis

            f = data(fit)
            assert f["spin"] == spin
            self.basis = Basis(n, **f["basis"])
            assert f["names"] == self.basis.names
            self.w = np.array(f["w"]) * np.sqrt(rs / f.get("rs", 32))
            if "pattern" in f:
                from domains import pattern

                pattern(self, f["pattern"])
            if "elastic" in f:
                from elastic import Elastic

                e = f["elastic"]
                self.elastic = Elastic(n, e["anis"])
                assert self.elastic.names == e["names"]
                self.ew = np.array(e["w"]) * np.sqrt(rs / 32)
            if "params" in f:
                assert f["rs"] == rs
                self.p[:] = f["params"]
                self.p[101] = tw
                if f["n"] != n:
                    assert f["n"] == 64 and n == 128
                    self.p[[39, 72, 98, 99]] *= 2
                assert self.p[99] == (n if spin == "polar" else n // 2)
                assert self.p[104] == int(spin == "polar")

        if self.pure:
            for i, j in [(10, 19), (24, 29), (32, 39), (47, 52), (55, 62), (65, 72)]:
                assert not self.p[i:j].any()
            np.testing.assert_array_equal(self.p[73:81], self.p[81:89])

    def ev(self, x, mode=0):
        z = State.ev(self, x, mode)
        if self.fit:
            f = self.basis.ev(x, self.w)
            if self.elastic is not None:
                f += self.elastic.ev(x, self.ew)
            z[:, 0] += f[:, 0]
            z[:, 2] += f[:, 1]
            z[:, 5:] += f[:, 2:]
        return z

    def colors(self, x):
        if self.spin == "polar":
            return State.colors(self, x)
        return Stripe.colors(self, x)


def examples(n, tw):
    k = "Trepeat" if n == 64 else ("hung10" if not tw else "extended224_11")
    return bank(k)[0]
