"""Starting states for any torus from the published 6x48 parameters: fitted mean field, pair factors by distance, backflow by direction."""
import numpy as np, hubbf as H, mf
D = "/home/claude/ext/qmbl-hubbard-6x48/"
FIT = {132: [-5.710e-02, -2.980e-02, -4.213e-01, -1.209e-01, 1.900e-02, -8.694e-01, -5.000e-04, 2.200e-02, 1.160e-02, 6.572e-01], 126: [-0.0361, -0.0184, -0.4763, -0.0549, 0.0086, -0.5519, 0.0001, -0.0089, 0.0304, 0.7101]}
def pair_by_distance(lat, w, old):          # average over the old lattice, clamp the displacement on the new one
    dx = lambda l: np.minimum((l.x[:, None] - l.x[None]) % l.lx, (l.x[None] - l.x[:, None]) % l.lx); dy = lambda l: np.minimum((l.y[:, None] - l.y[None]) % l.ly, (l.y[None] - l.y[:, None]) % l.ly)
    a, b = dx(old), dy(old); s = np.zeros((old.lx // 2 + 1, old.ly // 2 + 1)); n = s.copy(); np.add.at(s, (a, b), w); np.add.at(n, (a, b), 1); s /= n
    return s[np.minimum(dx(lat), old.lx // 2), np.minimum(dy(lat), old.ly // 2)]
def published(ref=132): return H.load_6x48(D + {132: "u8-nf132/stripes/record_6x48_U8_N132.npz", 126: "u8-nf126/stripes/record_6x48_U8_N126.npz"}[ref])
def start(lx, ly, lam, p=None, ref=132, y0=-0.5):
    old, Z0, c0, w0, u0 = published(ref); lat = H.Lattice(lx, ly); Z, gap, _ = mf.orbitals(lat, FIT[ref] if p is None else p, lam, y0)
    c = np.broadcast_to(c0[:, :1], (2, lat.L, lat.E)).copy(); return lat, Z, c, pair_by_distance(lat, w0, old), pair_by_distance(lat, u0, old), gap
