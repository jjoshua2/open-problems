"""Kernel for the fcc entries without a three-electron term (#127, #128): the shared verifier's compiled code (jjoshua2/verifier
pull request 14, capped3d.cpp, commit ae488c3) with the entry's own cut-off and numbers. One-electron moves update instead of recomputing."""
import ctypes as C, glob, os, subprocess, importlib.util, numpy as np
from par3d import shells, uc
HERE = os.path.dirname(os.path.abspath(__file__)); D = C.c_double; pt = lambda a: a.ctypes.data_as(C.c_void_p); con = lambda a, t=np.float64: np.ascontiguousarray(a, dtype=t)
def lib():
    so = HERE + '/so/capped3d.so'; src = HERE + '/capped3d.cpp'
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        b = glob.glob(os.path.dirname(np.__file__) + '.libs/libscipy_openblas64_*')[0]
        subprocess.run(['g++', '-O3', '-march=native', '-mprefer-vector-width=512', '-ffast-math', '-fno-finite-math-only', '-fopenmp', '-shared', '-fPIC', '-std=c++17', '-DREAL=double',
                        src, '-o', f'{so}.{os.getpid()}', b, '-Wl,-rpath,' + os.path.dirname(b), '-lmvec', '-lm'], check=True); os.replace(f'{so}.{os.getpid()}', so)
    return C.CDLL(so)
class Cap3:
    def __init__(s, info, inst, p, A):
        assert set(p) == {'u_par', 'u_anti', 'eta_par', 'eta_anti', 'p', 'theta36'} and inst['lattice'] == 'fcc', sorted(p)
        q = inst['params']; nu, nd = int(q['N_up']), int(q['N_dn']); s.n = nu + nd; s.nc = 3 * s.n
        sp = importlib.util.spec_from_file_location('st3c', f"{HERE}/../{info['file']}"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); Lc = float(m.LC)
        A = con(A); B = 2 * np.pi * np.linalg.inv(A).T; sh = shells(B, 5); G = con([g for (e, gs), _ in zip(sh, p['p']) for g in gs]); ix = con([j for j, ((e, gs), _) in enumerate(zip(sh, p['p'])) for g in gs], np.int32)
        kk = con([g for e, gs in sh for g in gs][:(nu - 1) // 2]); assert (nu - 1) // 2 in np.cumsum([len(gs) for _, gs in sh]) and nu == nd
        w = lambda c: c * Lc ** (3. + np.arange(len(c))); side = 2 * float(np.max(np.abs(A))); s.l = lib(); s._name = 'capped3d'
        s.l.setup(nu, nd, pt(A), pt(con(np.linalg.inv(A))), 1, D(side), D(Lc), len(p['p']), len(G), pt(G), pt(ix), len(kk), pt(kk), len(kk), pt(kk), D(5.25 / (side / 8 ** .5)))
        s.l.setcap(D(2.)); a = [con(np.r_[w(uc(p['u_par'], .25, Lc)), w(uc(p['u_anti'], .5, Lc))]), con(np.r_[w(p['eta_par']), w(p['eta_anti'])]), con(p['p']), np.zeros(len(p['p'])), np.zeros((8, 8))]; assert a[0].size == 18 and a[1].size == 16
        s.l.setpar(*map(pt, a))
    def logpsi(s, x):
        x = con(x); la, sg = np.empty(len(x)), np.empty(len(x)); s.l.logs(len(x), pt(x), pt(la), pt(sg)); return sg, la
    def lap(s, x):
        x = con(x); o = np.empty((len(x), 4)); s.l.energy(len(x), pt(x), pt(o)); return o[:, 3].copy(), o[:, 1].copy(), o[:, 2].copy()
    def run(s, x, la, step, disp, logu, A):
        k, nc = logu.shape; x = np.array(x, float, order='C'); la = np.array(la, float); d = np.asarray(disp).reshape(k, nc, s.n, 3); hit = np.any(d != 0, -1); one = bool((hit.sum(-1) <= 1).all()); acc = np.empty(nc, np.int32)
        if one: e = hit.argmax(-1); d = np.take_along_axis(d, e[..., None, None], 2)[:, :, 0]
        else: e = np.zeros(1)
        e, d, u = con(e, np.int32), con(d), con(logu); s.l.moves(nc, pt(x), pt(la), k, D(float(step)), int(one), pt(e), pt(d), pt(u), pt(acc))
        return x, la, np.broadcast_to(acc / k, (1, nc)).copy()      # only the mean over the moves is used
