"""Start for another cell from a fitted smooth state.

    python transfer.py source.npz N_source rs_source out.npz        env NE, RS of the new cell

Lengths in units of rs carry over.  Charge terms grow like sqrt(rs) (zero-point motion against the Coulomb force), shell terms are functions of
|q| rs divided by N.  The contact term rs r exp(-r^2) grows like rs, as it must at contact, but where electrons really are (r > 0.9) it is part of the
charge term: this tail, written in the Gaussians of the pair function, moves with the rest (law of the thread "Train electron gas across sizes").  The argument of the capped three-electron field is a sum over all electrons, so its constant f0 has to be set again in every
cell: far from zero the cap turns the field into a step, whose kinetic energy no sample ever sees.
"""

import sys

if __name__ == "__main__":
    SOURCE, N1, RS1, OUT = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]

import numpy as np

import fn
import jstate as js
import newton as nw
import smooth

FIELD = ("f0", "fg", "fv", "ft", "fs")
TAIL = np.array(
    [0.034, -0.917, 0.699, 0.578, -0.185, 0.065, -0.013]
)  # r exp(-r^2) beyond r = 0.9 in the Gaussians of jstate.PW
CONTACT = np.array([1 / 3, 1])  # strength of the contact term for equal and opposite spins, in units of rs


def shells(N):
    """|q| rs of the first eight shells"""
    waves = np.array(js.waves(36))
    return 2 * np.sqrt(np.pi / N) * np.sqrt(np.unique((waves**2).sum(1))[:8])


def move(P, N1, rs1, N2, rs2):
    P = {k: np.array(v, float) for k, v in P.items()}
    q1, q2 = shells(N1), shells(N2)
    tail = np.outer(TAIL, CONTACT)
    P["u"] += rs1 * tail
    for k in ("u", "p", "fg", "fv", "ft", "fs"):
        P[k] = P[k] * np.sqrt(rs2 / rs1)
    P["u"] -= rs2 * tail
    for k, n in (("p", 4), ("ps", 4), ("fs", 8)):
        P[k] = np.interp(q2[:n], q1[:n], P[k]) * N1 / N2
    if N1 != N2:
        P["orb"] = 0 * P["orb"]
        P["flow"] = P["flow"] * N1 / N2
    if fn.U == fn.N:  # one spin: the spin density is the charge density
        for k, q in (("p", P["p"] + P["ps"]), ("ps", 0 * P["ps"]), ("flow", np.array([0, P["flow"].sum()]))):
            P[k] = q
    return P


def argument(P, x, eps=1e-3):
    """argument of the capped field: the field is linear in its parameters, so its value at a thousandth of their size is a thousandth of it"""
    scaled = lambda f: smooth.engine({k: v * f if k in FIELD else v for k, v in P.items()}, nw.RS).val(x)[:, 0]
    return (scaled(eps) - scaled(0)) / eps


def flux(o):
    """K <-lap log psi - 2 |grad log psi|^2>: zero for a smooth state, not zero when it has a jump or a kink that the samples miss"""
    return fn.mean_se(nw.K * (-o[..., 2] - 2 * o[..., 3]))


def equilibrate(P, x=None, seed=1, chains=256, burn=6000):
    """positions from psi^2 (from uniform random starts unless x is given) with the field centred on them"""
    x = fn.start(chains, seed) if x is None else x
    for turn in range(3):
        x = smooth.engine(P, nw.RS).vmc(x, seed + turn, burn // 3, 1, 1, nw.STEP)[0][:, -1]
        P["f0"] = P["f0"] - np.median(argument(P, x))
    xs, o, acc = smooth.engine(P, nw.RS).vmc(x, seed + 3, burn // 3, 16, 40, nw.STEP)
    e, a = o[..., 4], argument(P, xs[:, -1])
    kinetic = nw.K * o[..., 3].mean()
    spread = 1.4826 * np.median(abs(e - np.median(e)))
    print(
        "N %d rs %g: E %.1f +- %.1f, robust sd %.0f, R-hat %.3f, acceptance %.2f"
        % (nw.N, nw.RS, *fn.mean_se(e), spread, fn.rhat(e), acc.mean())
    )
    print(
        "  kinetic %.0f, T after refit %.2fe-3, flux %.0f +- %.0f, field argument %.2f +- %.2f"
        % (kinetic, 250 * nw.N / kinetic, *flux(o), a.mean(), a.std()),
        flush=True,
    )
    return xs[:, -1]


if __name__ == "__main__":
    state = move(nw.load(SOURCE)[0], N1, RS1, nw.N, nw.RS)
    nw.save(OUT, state, None, None, 0, equilibrate(state))
