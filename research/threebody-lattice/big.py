"""big.py sample|fit STATE TAG [batches]: do extra pair, doublon-holon and three-site factors lower the energy of a large backflow state?"""
import sys, os, time, ctypes as ct, numpy as np
h = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(h, "..", "hubbard-backflow")); import hubbf as H
lib = ct.CDLL(os.path.join(h, "libbig.so")); P, C, D = H.P, H.C, H.D
def geom(lat):
    S = lambda a, b: ((lat.x + a) % lat.lx) * lat.ly + (lat.y + b) % lat.ly
    dg = np.stack([S(1, 1), S(1, -1), S(-1, 1), S(-1, -1)], 1).astype(np.int32).copy(); shells = [(0, 1), (1, 0), (1, 1), (0, 2), (2, 0), (1, 2), (2, 1), (2, 2), (0, 3), (3, 0)]; pl, psh, seen = [], [], set()
    for k, (a, b) in enumerate(shells):
        for v in {(sa * a, sb * b) for sa in (1, -1) for sb in (1, -1)}:
            key = (v[0] % lat.lx, v[1] % lat.ly)
            if key in seen: continue
            seen.add(key); pl.append(S(*v)); psh.append(k)
    pl = np.stack(pl, 1).astype(np.int32).copy(); names = ["g"] + [f"J{t}{s[0]}{s[1]}" for s in shells for t in ("qq", "ss", "pp", "qp")] + [f"{a}{sh}_{m}" for sh in (1, 2) for m in (1, 2, 3, 4) for a in ("DH", "HD")]
    FAM = ["q:qq", "q:ss", "q:pp", "q:qp", "p:qq", "p:ss", "p:pp", "p:qp", "s:sq", "s:sp"]; names += [c + f for c in ("Ex", "Ey", "M", "Q") for f in FAM]
    return dict(dg=dg, pl=pl, psh=np.array(psh, np.int32), nsh=len(shells), names=names)
def gargs(lat, g, U): return (C(lat.L), P(lat.nn), P(g["dg"]), C(g["pl"].shape[1]), P(g["pl"]), P(g["psh"]), C(g["nsh"]), D(U))
def ratios(st, conf, single=True):
    l = st.lat; n = len(conf); out = np.zeros((n, 8 * l.L), np.float32); ol = np.zeros(n); bad = (lib.rat_f if single else lib.rat_d)(*st._a(single), C(n), P(conf), P(ol), P(out)); assert bad == 0; return out, ol
def dvec(lat, g, U, conf, r): K = len(g["names"]); n = len(conf); e = np.zeros(n); O = np.zeros((n, K)); D_ = O.copy(); lib.dvec(*gargs(lat, g, U), C(n), P(conf), P(r), P(e), P(O), P(D_)); return e, O, D_
def rew(lat, g, U, conf, r, lam): lam = np.ascontiguousarray(np.atleast_2d(lam)); e = np.zeros((len(conf), len(lam))); lib.rew(*gargs(lat, g, U), C(len(conf)), P(conf), P(r), C(len(lam)), P(lam), P(e)); return e
def load(name):
    E = "/home/claude/ext/qmbl-hubbard-6x48/"; f = {"n132": "u8-nf132/stripes/record_6x48_U8_N132.npz", "n126": "u8-nf126/stripes/record_6x48_U8_N126.npz", "pr30": "u8-nf132/state.npz"}[name]; nup = 126 if name == "n126" else 132
    lat, Z, c, w, u = H.load_6x48(E + f); return lat, H.State(lat, H.tensor(lat, Z, c), w, u), nup
