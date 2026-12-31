"""Start for another cell from a fitted state, plain or with its factor.

    python transfer.py source.npz N_source rs_source out.npz        env NE, NU, RS of the new cell

Lengths in units of rs carry over.  Charge terms grow like sqrt(rs) (zero-point motion against the Coulomb force), shell terms are functions of
|q| rs divided by N.  The contact term rs r exp(-r^2) grows like rs, as it must at contact, but where electrons really are (r > 0.9) it is part of the
charge term: this tail, written in the Gaussians of the pair function, moves with the rest (law of the thread "Train electron gas across sizes").

A refit lets wide Gaussians and shell terms drift far apart and cancel, so what carries over is their sum at each wavelength (`move`).  The factor's
settings follow from their units (`carry`).  The argument of the capped three-electron field is a sum over all electrons, so its constant f0 has to be
set again in every cell: far from zero the cap turns the field into a step, whose kinetic energy no sample ever sees.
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


def smooth_pair(C, P, tau, s):
    """pair function without the shells for like (0) or unlike (1) spins"""
    q = 2 * tau / js.RW**2
    contact = C.rs * CONTACT[s] * np.sqrt(2 * tau) * np.exp(-2 * tau)
    ripples = np.polynomial.polynomial.polyval(q, js.LAGUERRE @ P["ur"][:, s]) * np.exp(-q / 2)
    return contact + ripples + np.exp(-tau[..., None] / js.PW**2) @ P["u"][:, s]


def flow_pair(C, P, tau, s):
    """the function whose gradient is the backflow, without the long-wave flow"""
    return np.exp(-tau[..., None] / js.PW**2) @ (-(js.PW**2) * P["h"][:, s])


def on_shells(C, P, function, n=128):
    """Fourier components of a pair function on the first eight shells: sum and difference of the two spin pairs, halved"""
    g = 1 - np.cos(2 * np.pi * np.arange(n) / n)
    g = g * (1 + g / 6 + 2 * g * g / 45) / C.k**2
    tau = g[:, None] + g[None]
    waves, shell = np.asarray(C.sh), np.asarray(C.shi)
    out = []
    for s in (0, 1):
        f = np.real(np.fft.fft2(function(C, P, tau, s))) * (C.L / n) ** 2
        f = f[waves[:, 0] % n, waves[:, 1] % n]
        out.append(np.array([f[shell == i].mean() for i in range(8)]))
    return (out[0] + out[1]) / 2, (out[0] - out[1]) / 2


def move(P, N1, rs1, N2, rs2):
    """What has to carry over is the whole pair function at every wavelength.  Its shell terms alone do not: wide Gaussians and shells can stand in for each
    other, and a refit lets them drift far apart (25 against -33).  Between the shells of the old cell the pair function is interpolated, below them it
    grows like q^(-3/2) for the density (zero-point motion of the plasma oscillation), like 1/q for the spin."""
    P = {k: np.array(v, float) for k, v in P.items()}
    one = fn.U == fn.N
    old, new = js.Cell(N1, rs1, N1 if one else N1 // 2), js.Cell(N2, rs2, fn.U)
    q1, q2 = shells(N1), shells(N2)
    waves, back = on_shells(old, P, smooth_pair), on_shells(old, P, flow_pair)
    grow = np.sqrt(rs2 / rs1)
    whole = [grow * (waves[0] + P["p"] * old.L**2), (grow if one else 1) * (waves[1] + P["ps"] * old.L**2)]
    shift = [
        back[0] - old.L**2 / 2 * np.r_[P["flow"][1], np.zeros(7)],
        back[1] - old.L**2 / 2 * np.r_[P["flow"][0], np.zeros(7)],
    ]
    tail = np.outer(TAIL, CONTACT)
    P["u"] += rs1 * tail
    for k in ("u", "ur", "fg", "fv", "ft", "fs"):
        P[k] = P[k] * grow
    P["u"] -= rs2 * tail
    P["fs"] = np.interp(q2, q1, P["fs"]) * N1 / N2
    waves, back = on_shells(new, P, smooth_pair), on_shells(new, P, flow_pair)
    between = lambda f, power: np.interp(q2, q1, f * q1**power) / q2**power
    P["p"], P["ps"] = ((between(f, a) - w) / new.L**2 for f, w, a in zip(whole, waves, (1.5, 1.5 if one else 1.0)))
    P["flow"] = np.array([(back[i] - between(shift[i], 1.0))[0] * 2 / new.L**2 for i in (1, 0)])
    if one:  # one spin: the spin density is the charge density
        P["p"], P["ps"], P["flow"] = P["p"] + P["ps"], 0 * P["ps"], np.array([P["flow"].sum(), 0.0])
    return P


def carry(D, T0, N1, rs1, N2, rs2):
    """settings of the factor: its times grow with N, because energies are per electron, and like the period of the plasma oscillation"""
    n, r = N2 / N1, rs2 / rs1
    T, w, m, c, h = D
    return np.array([T * n * r**1.5, w / (n**0.5 * r**1.5), m, c * n**0.5, h / r**2]), T0 * n * r**1.5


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


def settle(Pt, Pr, D, T0, seed=1, chains=256):
    """positions from psi'^2, starting from the front's own, with the two fields and the middle of the factor centred on them"""
    x = fn.start(chains, seed)
    whole = nw.whole(Pt, Pr)
    for turn in range(3):
        x = smooth.engine(whole, nw.RS).vmc(x, seed + turn, (3000, 500, 500)[turn], 1, 1, nw.STEP)[0][:, -1]
        for P in (Pt, Pr):
            P["f0"] = P["f0"] - np.median(argument({**whole, **P}, x))
        whole = nw.whole(Pt, Pr)
    D[2] = np.median(smooth.engine(whole, nw.RS).ev(x)[0][:, 4])
    level = nw.pmap(lambda v, y: nw.A(Pt, Pr, v, y))
    for turn in range(3):
        x = nw.sample(Pt, Pr, D, T0, x, seed + 10 + turn, 60, 1, guided=True)[0][:, -1]
        free = D.copy()
        free[1] = 1e12  # without the bound the action is the local energy at the end of the path, minus m
        D[2] += np.median(level(nw.settings(free, T0), x.reshape(-1, nw.N, 2)))
    xs, _, acc = nw.sample(Pt, Pr, D, T0, x, seed + 20, 30, 8, guided=True)
    e, w = nw.energy(Pt, Pr, D, T0, xs)[1], nw.weights(Pt, Pr, D, T0, xs)
    print(
        "N %d rs %g: E %.1f +- %.1f, robust sd %.0f"
        % (nw.N, nw.RS, *fn.weighted(e, w), 1.4826 * np.median(abs(e - np.median(e)))),
        end=" ",
    )
    print(
        "T %.2fe-3 T0 %.2fe-3 w %.0f m %.0f c %.0f h %.0f" % (1e3 * D[0], 1e3 * T0, *D[1:]),
        "acceptance",
        acc.round(2),
        flush=True,
    )
    return xs[:, -1]


if __name__ == "__main__":
    Pt, Pr, D, T0, _ = nw.load(SOURCE)
    Pt = move(Pt, N1, RS1, nw.N, nw.RS)
    if D is None:
        nw.save(OUT, Pt, None, None, 0, equilibrate(Pt))
    else:
        Pr = {k: v for k, v in move({**Pt, **Pr}, N1, RS1, nw.N, nw.RS).items() if k in nw.OWN}
        D, T0 = carry(D, T0, N1, RS1, nw.N, nw.RS)
        nw.save(OUT, Pt, Pr, D, T0, settle(Pt, Pr, D, T0))
