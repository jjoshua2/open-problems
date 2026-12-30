"""BCC64 polarized, rs80 by default. All positions are in bohr. Rebuild fresh chains from seeds."""

import hashlib
import sys
import time
from pathlib import Path

import engine
import numpy as np
from engine import Engine
from start import lattice_of

I = {
    "model": "HEG3D",
    "lattice": "bcc",
    "n_sites": 64,
    "boundary": "P",
    "params": {"N_up": 64, "N_dn": 0, "rs": 80, "twist": "Gamma"},
}
path = Path(engine.__file__).resolve().parents[1] / "states/HEG3D/bcc_64_P_64_0_80/params.npz"
assert (
    hashlib.sha256(path.read_bytes()).hexdigest()
    == "11ca6f79fadf8c1134bc3db2607e9a9b5d83d1ee0812227dab13413a5416a800"
)
P = dict(np.load(path, allow_pickle=False))


def measures(E, p, x):
    e, l, s, lap, g = E.energy(p, x)
    order = (
        abs(np.exp(1j * (x.reshape(-1, 64, 3) / E.rs) @ p["order"][:, :3].T).mean(1)) ** 2
    ).mean(1)
    r = np.stack(
        (
            e * 1e6 / 64,
            l,
            -(lap + g) * 1e6 / (2 * 64 * E.rs**2),
            g * 1e6 / (2 * 64 * E.rs**2),
            order,
        ),
        axis=-1,
    )
    assert np.isfinite(r).all() and (np.abs(s) == 1).all()
    return r


def sample(tag, p, seed, n, blocks, plain=1400, burn=500, *, instance=I):
    t = time.monotonic()
    E = Engine(instance, p, "double")
    assert E.n == E.nup == 64 and E.dim == 3 and instance["lattice"] == "bcc"

    def report(*args):
        print(tag, *args, round(time.monotonic() - t, 2), flush=True)

    rng = np.random.default_rng(seed)
    z = rng.normal(size=(n // 2, 64, 3)) * 0.8 / E.rs**0.25 + lattice_of(instance)[1]
    u = rng.random(size=(n // 2, 64, 3)) * E.cell.box
    x = E.rs * np.concatenate([z, u]).reshape(n, 192)
    warm = []

    def show(kind, j, width, acc):
        a = measures(E, p, x)
        warm.append([kind, j, width, acc, *a.reshape(2, n // 2, -1).mean(1).ravel()])
        report("burn", np.round(warm[-1], 4))

    def step(q, tau, k, drift):
        return E.sample(p, q, tau, k, rng.integers(2**62), drift=drift)

    width = 12.0
    for j in range(50, plain + 1, 50):
        x[n // 2 :], _, ac = step(x[n // 2 :], width**2, 50, 0)
        width *= np.exp(ac - 0.45)
        if j in (50, 400, 800, plain):
            show(0, j, width, ac)
    tau = 0.05 * E.rs**1.5 / 4
    for j in range(10, burn + 1, 10):
        x, _, ac = step(x, tau, 10, 1)
        tau *= np.exp(ac - 0.6)
        x, _, _ = step(x, tau / 8, 5, 0)
        if j in (10, 100, 300, burn):
            show(1, j, tau, ac)
    rows = []
    pos = []
    accept = []
    for b in range(1, blocks + 1):
        x, _, a = step(x, tau, 4, 1)
        x, _, c = step(x, tau / 8, 4, 0)
        rows.append(measures(E, p, x))
        pos.append(x.copy())
        accept.append((a, c))
        if b in (1, 8) or b % 32 == 0 or b == blocks:
            r = np.array(rows).mean(0)
            report(
                "blocks",
                b,
                "e",
                r[:, 0].mean(),
                r[:, 0].std(ddof=1) / np.sqrt(n),
                "starts",
                r[:, 0].reshape(2, -1).mean(1),
                "Tdiff",
                (r[:, 2] - r[:, 3]).mean(),
                "Q",
                r[:, 4].reshape(2, -1).mean(1),
            )
            np.savez(
                tag + ".tmp.npz",
                seed=seed,
                rows=rows,
                x=pos,
                tau=tau,
                accept=accept,
                warm=warm,
                seconds=time.monotonic() - t,
            )
            Path(tag + ".tmp.npz").replace(tag + ".npz")


if __name__ == "__main__":
    tag, seed, n, b = sys.argv[1:]
    sample(tag, P, int(seed), int(n), int(b))
