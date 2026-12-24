"""128e cells of lowq/phase.md: U=((12,-8),(-2,12)), twists (1,0) and (1,1); PM fluid and stripe crystal."""
import env, sys
import tri_build, compete
env.fix()
import largecell
from compete import *
import forecast128 as fc

libL = ct.CDLL('./competition/large.so')
libL.fermion.argtypes = fn.argtypes; libL.fermion.restype = None

def lattice_sites():
    k = fc.sp.grid @ np.linalg.inv(fc.U)
    X = fc.sp.grid[np.all((k >= -1.e-8) & (k < 1 - 1.e-8), axis=1)] @ fc.a
    assert len(X) == 128
    return X

class Cell128:
    def __init__(self, name, r, j, p0=None):
        assert name in ('PM', 'stripe', 'nematic')
        self.name = name; self.r = r; self.j = j; self.K = 5e5 / (128 * r * r)
        self.crystal = name == 'stripe'
        self.u = 64
        base = 'stripe' if self.crystal else 'PM'
        p = np.array(load(base + '32')['history'][-1]['p'])
        # density scaling as in lowq/dens128 and competition/transport: amplitudes ~ sqrt(rs/32)
        p[1:40] *= np.sqrt(r / 32); p[42:73] *= np.sqrt(r / 32)
        p[[39, 72, 98, 99]] *= 2
        X = lattice_sites()
        t = fc.twists[j]
        if self.crystal:
            nn = np.round(X @ np.linalg.inv(fc.a)).astype(int)
            up = X[nn[:, 0] % 2 == 0]; dn = X[nn[:, 0] % 2 == 1]
            assert len(up) == 64 and len(dn) == 64
            self.sites = np.ascontiguousarray(np.r_[up, dn])
        else:
            q = (fc.sp.grid + np.array(t) / 2) @ fc.B; v = q[np.argsort((q * q).sum(1))]
            assert np.linalg.norm(v[64]) > np.linalg.norm(v[63]) + 1.e-7
            if name == 'nematic':
                # elliptic (quadrupolar) occupation as in competition Cell 'nematic': d2 + 0.36*(2 ky^2 - d2)
                ky = q @ np.array([.5, np.sqrt(.75)]); d2 = (q * q).sum(1)
                ie = np.argsort(np.round(d2 + .36 * (2 * ky ** 2 - d2), 10), kind='stable')
                se = np.sort((d2 + .36 * (2 * ky ** 2 - d2))[ie][:66])
                assert se[64] > se[63] + 1.e-7
                v = q[ie]
            qq = v[:64]; h = qq[(qq[:, 0] > 1.e-8) | ((abs(qq[:, 0]) < 1.e-8) & (qq[:, 1] > 0))]
            self.sites = np.ascontiguousarray(np.tile(h, (2, 1))); assert self.sites.shape == (64, 2)
        self.p = np.r_[p, t[1]]
        if p0 is not None: self.p = np.array(p0)
        self.X = X
    def call(self, p, x, features=False, spec=None):
        x = np.ascontiguousarray(x.reshape(-1, 256), float); p = np.ascontiguousarray(p, float)
        seed, count, burn, thin = spec or (0, 0, 0, 0)
        out = np.empty((len(x), count, 263) if seed else (len(x), 259))
        F = np.empty((len(x), 25, 257)) if features else None
        libL.fermion(2, 128, self.r, p.ctypes.data, self.sites.ctypes.data, seed, len(x), burn, count, thin, .145, x.ctypes.data, out.ctypes.data, F.ctypes.data if features else None)
        assert np.isfinite(out).all()
        return out, F
    def draw(self, p, seed, ch, count, burn, thin):
        rng = np.random.default_rng(seed)
        x = rng.random((ch, 128, 2)) @ fc.L
        for i in range(1, ch, 2): x[i] = rng.permutation(self.X) + rng.normal(size=self.X.shape) * .29
        if self.crystal:
            for i in range(0, ch, 2): x[i] = rng.permutation(self.X) + rng.normal(size=self.X.shape) * .40
        return self.call(p, x, spec=(seed, count, burn, thin))[0]
