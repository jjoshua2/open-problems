"""Python side of engine.cpp. Positions in units of rs, energies in microhartree per electron."""

import ctypes as ct, os, subprocess, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N = int(os.environ.get("NE", 26))
U = int(os.environ.get("NU", N // 2))  # electrons with spin up
H = 2 * N
SO = f"{HERE}/engine{N}.so" if U == N // 2 else f"{HERE}/engine{N}_{U}.so"
if not os.path.exists(SO) or os.path.getmtime(SO) < max(
    os.path.getmtime(f"{HERE}/{a}")
    for a in ("engine.cpp", "exchange.h", "clock.h", "cheap.h", "fast.h", "fields.h", "mover.h", "descend.h")
):
    subprocess.run(["bash", HERE + "/build.sh", str(N), str(U)], check=True)
lib = ct.CDLL(SO)
P = ct.c_void_p
D = ct.c_double
I = ct.c_int
lib.evaluate.argtypes = [D, P, P, P, I, I, I, P, P, P]
lib.evaluate.restype = None
lib.parts.argtypes = [D, P, P, P, I, I, I, P, P, P, P]
lib.parts.restype = None
lib.values.argtypes = [D, P, P, P, I, I, I, P, P]
lib.values.restype = None
lib.fast_values.argtypes = [D, P, P, P, I, I, I, P, P]
lib.fast_values.restype = None
lib.vmc.argtypes = [D, P, P, P, I, I, I, ct.c_long, I, I, I, D, P, P, P, P]
lib.vmc.restype = None
lib.fast_vmc.argtypes = lib.vmc.argtypes
lib.fast_vmc.restype = None
lib.dmc.argtypes = [D, P, P, P, I, I, I, ct.c_long, D, D, I, I, P, P]
lib.dmc.restype = None
lib.dvmc.argtypes = [D, P, P, P, P, P, P, I, I, P, I, ct.c_long, I, I, I, D, P, P, P]
lib.dvmc.restype = None
lib.svmc.argtypes = [D, P, P, P, P, P, P, I, I, P, I, ct.c_long, I, I, I, I, D, P, P, P]
lib.svmc.restype = None
lib.cheap_eval.argtypes = [D, P, P, P, I, I, P, P, I, I, P, P, P]
lib.cheap_eval.restype = None
lib.cheap_pass.argtypes = [D, P, P, P, I, I, P, I, I, P, P, P]
lib.cheap_pass.restype = None
lib.cheap_svmc.argtypes = [D, P, P, P, I, I, P, P, I, I, ct.c_long, I, I, I, I, D, P, P, P]
lib.cheap_svmc.restype = None
lib.denergy.argtypes = [D, P, P, P, P, P, P, I, I, P, I, P, I, D, P]
lib.denergy.restype = None
lib.clocks.argtypes = [D, P, P, P, I, I, P, I, P, I, D, P, P, P]
lib.clocks.restype = None
lib.mover_sample.argtypes = [D, P, P, P, I, I, P, P, I, P, I, ct.c_long, I, I, I, I, I, D, D, P, P, P]
lib.mover_sample.restype = None
lib.mover_action.argtypes = [D, P, P, P, I, I, P, P, I, I, P, I, D, P]
lib.mover_action.restype = None
lib.mover_energy.argtypes = [D, P, P, P, I, I, P, P, I, I, P, I, D, P]
lib.mover_energy.restype = None
lib.mover_paths.argtypes = [D, P, P, P, I, I, P, P, I, I, P, D, P]
lib.mover_paths.restype = None
lib.mover_probe.argtypes = [D, P, P, P, I, I, P, P, I, I, P, I, ct.c_long, D, P, P]
lib.mover_probe.restype = None
lib.mover_walk.argtypes = [D, P, P, P, I, I, P, P, I, ct.c_long, I, D, P, P, P]
lib.mover_walk.restype = None
L = np.sqrt(N * np.pi)
PARENT = os.environ.get("PARENT26", "/home/user/hpf/research/heg-periodic-fields")


def f8(a):
    return np.ascontiguousarray(a, dtype=np.float64)


class State:
    def __init__(self, rs, base, field, node=(), kind=1):
        self.rs = float(rs)
        self.b = f8(base)
        self.f = f8(field)
        c = np.zeros(64)
        c[: len(node)] = node
        self.c = c
        self.kind = kind

    def copy(self, **kw):
        s = State(self.rs, self.b, self.f, self.c, self.kind)
        for k, v in kw.items():
            setattr(s, k, v)
        return s

    def with_c(self, d, kind=None):
        s = self.copy(c=self.c.copy())
        for k, v in d.items():
            s.c[k] = v
        if kind is not None:
            s.kind = kind
        return s

    def ev(self, x):
        x = f8(x).reshape(-1, H)
        o = np.empty((len(x), 6))
        g = np.empty((len(x), H))
        lib.evaluate(
            self.rs,
            self.b.ctypes.data,
            self.f.ctypes.data,
            self.c.ctypes.data,
            64,
            self.kind,
            len(x),
            x.ctypes.data,
            o.ctypes.data,
            g.ctypes.data,
        )
        return o, g

    def parts(self, x):
        x = f8(x).reshape(-1, H)
        m = len(x)
        o = np.empty((m, 6))
        a = np.empty((m, H))
        b = np.empty((m, H))
        lib.parts(
            self.rs,
            self.b.ctypes.data,
            self.f.ctypes.data,
            self.c.ctypes.data,
            64,
            self.kind,
            m,
            x.ctypes.data,
            o.ctypes.data,
            a.ctypes.data,
            b.ctypes.data,
        )
        return o, a, b

    def val(self, x):
        x = f8(x).reshape(-1, H)
        o = np.empty((len(x), 2))
        lib.values(
            self.rs,
            self.b.ctypes.data,
            self.f.ctypes.data,
            self.c.ctypes.data,
            64,
            self.kind,
            len(x),
            x.ctypes.data,
            o.ctypes.data,
        )
        return o

    def fval(self, x):
        """val() for smooth states through fast.h"""
        x = f8(x).reshape(-1, H)
        o = np.empty((len(x), 2))
        lib.fast_values(
            self.rs,
            self.b.ctypes.data,
            self.f.ctypes.data,
            self.c.ctypes.data,
            64,
            self.kind,
            len(x),
            x.ctypes.data,
            o.ctypes.data,
        )
        return o

    def vmc(self, x, seed, burn, count, thin, step=0.15):
        x = f8(x).reshape(-1, H).copy()
        m = len(x)
        xs = np.empty((m, count, H))
        os_ = np.empty((m, count, 6))
        a = np.empty(m)
        (lib.fast_vmc if self.kind == 1 and self.c[40] else lib.vmc)(
            self.rs,
            self.b.ctypes.data,
            self.f.ctypes.data,
            self.c.ctypes.data,
            64,
            self.kind,
            m,
            seed,
            burn,
            count,
            thin,
            step,
            x.ctypes.data,
            xs.ctypes.data,
            os_.ctypes.data,
            a.ctypes.data,
        )
        return xs, os_, a


def _ref(r):
    return r.b.ctypes.data, r.f.ctypes.data, r.c.ctypes.data


def dvmc(s, tw, x, seed, burn, count, thin, step=0.13, ref=None):
    x = f8(x).reshape(-1, H).copy()
    m = len(x)
    xs = np.empty((m, count, H))
    a = np.empty(m)
    tw = f8(tw)
    lib.dvmc(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        *_ref(ref or s),
        64,
        s.kind,
        tw.ctypes.data,
        m,
        seed,
        burn,
        count,
        thin,
        step,
        x.ctypes.data,
        xs.ctypes.data,
        a.ctypes.data,
    )
    return xs, a


def svmc(s, tw, x, seed, burn, count, thin, step=0.13, ref=None, sub=8):
    """like dvmc, but the factor is tested once per `sub` moves of the state in front; acceptance columns: cheap moves, factor tests"""
    x = f8(x).reshape(-1, H).copy()
    m = len(x)
    xs = np.empty((m, count, H))
    a = np.empty((m, 2))
    tw = f8(tw)
    lib.svmc(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        *_ref(ref or s),
        64,
        s.kind,
        tw.ctypes.data,
        m,
        seed,
        burn,
        count,
        thin,
        sub,
        step,
        x.ctypes.data,
        xs.ctypes.data,
        a.ctypes.data,
    )
    return xs, a


def cheap_eval(s, par, tw, x, complete=False):
    """B (complete: E_L of phi), |grad log phi|^2, chi and grad log phi of the factor built from a pair state (par from cheap.pack)"""
    x = f8(x).reshape(-1, H)
    o = np.empty((len(x), 3))
    g = np.empty((len(x), H))
    par, tw = f8(par), f8(tw)
    lib.cheap_eval(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        tw.ctypes.data,
        int(complete),
        len(x),
        x.ctypes.data,
        o.ctypes.data,
        g.ctypes.data,
    )
    return o, g


def cheap_pass(s, par, x, complete=True):
    """energy the factor is built from, |grad log phi|^2, |grad log D|^2, (sum_i |grad_i log D|^4)^(1/2); grad log phi"""
    x = f8(x)
    sh = x.shape[:-1]
    x = x.reshape(-1, H)
    o = np.empty((len(x), 4))
    g = np.empty((len(x), H))
    par = f8(par)
    lib.cheap_pass(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        int(complete),
        len(x),
        x.ctypes.data,
        o.ctypes.data,
        g.ctypes.data,
    )
    return o.reshape(*sh, 4), g.reshape(*sh, H)


def cheap_svmc(s, par, tw, x, seed, burn, count, thin, step=0.13, sub=8, complete=False):
    x = f8(x).reshape(-1, H).copy()
    m = len(x)
    xs = np.empty((m, count, H))
    a = np.empty((m, 2))
    par, tw = f8(par), f8(tw)
    lib.cheap_svmc(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        tw.ctypes.data,
        int(complete),
        m,
        seed,
        burn,
        count,
        thin,
        sub,
        step,
        x.ctypes.data,
        xs.ctypes.data,
        a.ctypes.data,
    )
    return xs, a


def denergy(s, tw, x, h=1e-3, nd=0, ref=None):
    x = f8(x)
    sh = x.shape[:-1]
    x = x.reshape(-1, H)
    o = np.empty((len(x), 5))
    tw = f8(tw)
    lib.denergy(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        *_ref(ref or s),
        64,
        s.kind,
        tw.ctypes.data,
        len(x),
        x.ctypes.data,
        nd,
        h,
        o.ctypes.data,
    )
    return o.reshape(*sh, 5)


def clocks(s, tw, x, h=1e-4, nd=0):
    x = f8(x).reshape(-1, H)
    tw = f8(tw)
    n = int(tw[0])
    e = np.empty(len(x))
    a = np.empty((len(x), n))
    da = np.empty((len(x), n, nd if 0 < nd < H else H))
    lib.clocks(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        tw.ctypes.data,
        len(x),
        x.ctypes.data,
        nd,
        h,
        e.ctypes.data,
        a.ctypes.data,
        da.ctypes.data,
    )
    return e, a, da


def rows(m, forms):
    """m and one row [T, w, T0, c] per form, as mover.h reads them"""
    return f8(np.concatenate([[m], np.ravel(forms)]))


def mover_sample(s, par, m, forms, f, x, seed, burn, count, thin, sub=24, direct=2, step=0.13, guide=0.0):
    """samples of the mixture sum_k psi'_k^2 exp(-2 f_k), times 1 + guide |grad log|D||^2 to visit the zeros more often; m: centre of the energy, forms: rows [T, w, T0, c].  Acceptance columns: cheap moves, factor tests, direct moves"""
    x = f8(x).reshape(-1, H).copy()
    ch = len(x)
    xs = np.empty((ch, count, H))
    a = np.empty((ch, 3))
    par, q, f = f8(par), rows(m, forms), f8(f)
    lib.mover_sample(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        q.ctypes.data,
        len(f),
        f.ctypes.data,
        ch,
        seed,
        burn,
        count,
        thin,
        sub,
        direct,
        step,
        guide,
        x.ctypes.data,
        xs.ctypes.data,
        a.ctypes.data,
    )
    return xs, a


def mover_walk(s, par, m, form, x, seed, moves, step):
    """x after `moves` Metropolis steps for psi'^2 that displace all electrons, log|psi'| there, share of accepted moves per chain"""
    x = f8(x).reshape(-1, H).copy()
    ch = len(x)
    log, a = np.empty(ch), np.empty(ch)
    par, q = f8(par), rows(m, [form])
    lib.mover_walk(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        q.ctypes.data,
        ch,
        seed,
        moves,
        step,
        x.ctypes.data,
        log.ctypes.data,
        a.ctypes.data,
    )
    return x, log, a / moves


def mover_energy(s, par, m, forms, x, h=3e-4, nd=0):
    """columns: log psi_theta, sign, E_L of psi_theta, then log|psi'|, sign, E_L of psi' per form"""
    x = f8(x)
    sh = x.shape[:-1]
    x = x.reshape(-1, H)
    n = len(forms)
    o = np.empty((len(x), 3 + 3 * n))
    par, q = f8(par), rows(m, forms)
    lib.mover_energy(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        q.ctypes.data,
        n,
        len(x),
        x.ctypes.data,
        nd,
        h,
        o.ctypes.data,
    )
    return o.reshape(*sh, 3 + 3 * n)


def mover_probe(s, par, m, forms, x, classes, seed, h=3e-4):
    """log psi_theta, sign, E_L of psi_theta, then log|psi'| - log|psi_theta| and its Laplacian per form, estimated from 2 x classes probes; grad log|psi_theta|"""
    x = f8(x)
    sh = x.shape[:-1]
    x = x.reshape(-1, H)
    n = len(forms)
    o, g = np.empty((len(x), 3 + 2 * n)), np.empty((len(x), H))
    par, q = f8(par), rows(m, forms)
    lib.mover_probe(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        q.ctypes.data,
        n,
        len(x),
        x.ctypes.data,
        classes,
        seed,
        h,
        o.ctypes.data,
        g.ctypes.data,
    )
    return o.reshape(*sh, 3 + 2 * n), g.reshape(*sh, H)


def mover_paths(s, par, m, forms, x, h):
    """-K lap psi / psi from finite differences of psi with step h: psi_theta, then psi' per form"""
    x = f8(x)
    sh = x.shape[:-1]
    x = x.reshape(-1, H)
    n = len(forms)
    o = np.empty((len(x), n + 1))
    par, q = f8(par), rows(m, forms)
    lib.mover_paths(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        q.ctypes.data,
        n,
        len(x),
        x.ctypes.data,
        h,
        o.ctypes.data,
    )
    return o.reshape(*sh, n + 1)


def mover_action(s, par, m, forms, x, nd=13, h=1e-6):
    """like mover_energy for forms that keep the zeros, with E_L of psi_theta + K |grad chi|^2 as energy: same mean, a tenth of the cost"""
    x = f8(x)
    sh = x.shape[:-1]
    x = x.reshape(-1, H)
    n = len(forms)
    o = np.empty((len(x), 3 + 3 * n))
    par, q = f8(par), rows(m, forms)
    lib.mover_action(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        par.ctypes.data,
        q.ctypes.data,
        n,
        len(x),
        x.ctypes.data,
        nd,
        h,
        o.ctypes.data,
    )
    return o.reshape(*sh, 3 + 3 * n)


def descend(s, par, x, seed, tau, eb, copies, steps, every):
    """mean weight of the descendants of every position, up to a constant the missing amplitude Psi0 / phi, for two halves of the copies, and the mean of E_L - eb on
    the way (descend.h): (positions, 4, times)"""
    x = f8(x).reshape(-1, H)
    par = f8(par)
    o = np.empty((len(x), 4, steps // every))
    lib.descend.argtypes = [D, P, P, P, I, I, P, I, P, ct.c_long, D, D, I, I, I, P]
    lib.descend.restype = None
    lib.descend(
        s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, 64, s.kind, par.ctypes.data, len(x), x.ctypes.data, seed, tau, eb, copies, steps, every, o.ctypes.data
    )  # fmt: skip
    return o


def dmc(s, x, seed, tau, eb, burn, count):
    x = f8(x).reshape(-1, H).copy()
    st = np.empty((count, 5))
    lib.dmc(
        s.rs,
        s.b.ctypes.data,
        s.f.ctypes.data,
        s.c.ctypes.data,
        64,
        s.kind,
        len(x),
        seed,
        tau,
        eb,
        burn,
        count,
        x.ctypes.data,
        st.ctypes.data,
    )
    return x, st


def block(e, nb=20):
    m = len(e) // nb * nb
    b = e[len(e) - m :].reshape(nb, -1).mean(1)
    return b.mean(), b.std(ddof=1) / np.sqrt(nb)


def load(name="modes/all-26_30.npz", rs=30, kind=1):
    z = np.load(f"{PARENT}/{name}")
    return State(rs, z["base"], z["field"], z["node"], kind)


def start(m, seed):
    return (np.random.default_rng(seed).random((m, H)) - 0.5) * L


def weighted(e, w):
    """weighted mean and its standard error over chains (axis 0)"""
    a, b = (w * e).sum(1), w.sum(1)
    m = a.sum() / b.sum()
    return m, np.sqrt(((a - m * b) ** 2).sum() * len(a) / (len(a) - 1)) / b.sum()


def mean_se(e):
    """mean and standard error over chains (axis 0)"""
    c = e.mean(1)
    return c.mean(), c.std(ddof=1) / np.sqrt(len(c))


def rhat(a):
    h = a.shape[1] // 2
    b = np.concatenate([a[:, :h], a[:, h : 2 * h]])
    W = b.var(1, ddof=1).mean()
    B = b.mean(1).var(ddof=1)
    return np.sqrt((h - 1) / h + B / W)
