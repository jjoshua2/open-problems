"""QMBL verifier host state: a propagator-backflow determinant times a two-body response, summed over the shifts of its stripes,
    Psi(x) = sum_b psi(T_b x), b in (0, 1, 2), weights (1, 1.4142135623730951, 1), T_b the shift by b sites along the long side (a shift by a whole period only flips the moments and leaves psi as it is).
    python op_verify.py score --state python:host_state.py:build --params state.npz ...
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. fast_host.cpp is compiled on first use into
$QMBL_BUILD_DIR, else next to this file, else a temporary folder. The wave function is described at the top of that file."""
import ctypes, glob, hashlib, os, subprocess, tempfile, numpy as np
_h = os.path.dirname(os.path.abspath(__file__)); C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
INTS = ("nn", "nb", "nbB"); REALS = ("Phi", "B", "h0", "h", "w", "u", "v", "t0", "t", "e0", "e", "eta", "g", "bPhi")
class Par(ctypes.Structure): _fields_ = [(k, C) for k in ("L", "N", "K", "KB", "nf", "nsh")] + [("U", D)] + [(k, VP) for k in INTS + ("shell",) + REALS + ("gf", "bPf")] + [("ns", C), ("ncl", C)] + [(k, VP) for k in ("nbS", "shS", "ycl")]

def library():
    src = os.path.join(_h, "fast_host.cpp"); blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""
    tag = hashlib.sha256(open(src, "rb").read() + blas.encode() + cpu.encode()).hexdigest()[:16]
    for d in filter(None, (os.environ.get("QMBL_BUILD_DIR"), _h, os.path.join(tempfile.gettempdir(), f"fast_host_{os.getuid()}"))):
        f = os.path.join(d, f"fast_host_{tag}.so")
        if os.path.exists(f): return ctypes.CDLL(f)
        try:
            os.makedirs(d, exist_ok=True); t = f + f".{os.getpid()}"; open(t, "w").close()      # the verifier mounts the state's folder read-only
            subprocess.run(["g++", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared", "-fPIC", "-std=c++17", src, blas, "-Wl,-rpath," + os.path.dirname(os.path.realpath(blas)), "-o", t], check=True); os.replace(t, f); return ctypes.CDLL(f)
        except OSError: continue
    raise RuntimeError("no writable folder for the compiled library")

def build(params_path):
    lib = library(); lib.host_new.restype = VP; d = {k: v for k, v in np.load(params_path).items()}; p = Par(); keep = []
    def ptr(a, t): a = np.ascontiguousarray(a, t); keep.append(a); return a.ctypes.data
    L = int(d["L"]); p.L, p.N, p.K, p.KB, p.nf, p.nsh, p.U = L, int(d["N"]), d["nb"].shape[1], d["nbB"].shape[1], 1, int(d["nsh"]), float(d["U"]); p.ns, p.ncl = d["nbS"].shape[1], int(d["ncl"])
    for k in INTS + ("nbS", "shS", "ycl"): setattr(p, k, ptr(d[k], np.int32))
    for k in REALS: setattr(p, k, ptr(d[k], np.float64))
    p.shell, p.gf, p.bPf = p.shS, p.g, p.bPhi; coef = ptr(d["coef"], np.float64); nb = 3; hosts = [VP(lib.host_new(ctypes.byref(p), VP(coef), D(float(d["c0"])))) for _ in range(nb)]      # one per shift: a host follows its Markov chains
    def one(h, x, _keep=keep):
        out = np.empty((len(x), 2)); lib.host_logpsi(h, ctypes.c_int64(len(x)), x.ctypes.data_as(VP), out.ctypes.data_as(VP)); return out[:, 0], np.where(np.cos(out[:, 1]) < 0, -1.0, 1.0)
    lx, ly = map(int, d["lattice"])
    def logpsi(x):                                      # site = column * ly + row; a shift moves the last b rows of every column to the front
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); q = x.reshape(-1, 2, lx, ly); l = np.empty((nb, len(x))); s = np.empty_like(l)
        for b, shift in enumerate((0, 1, 2)):
            front, back = q[..., ly - shift:], q[..., :ly - shift]; l[b], s[b] = one(hosts[b], np.ascontiguousarray(np.concatenate([front, back], -1)).reshape(-1, 2 * L))
            s[b] *= 1 - 2.0 * ((front.sum(-1, dtype=int) * back.sum(-1, dtype=int)).sum((1, 2)) % 2)      # electrons put back in the order of their sites
        m = l.max(0); a = (np.asarray((1, 1.4142135623730951, 1))[:, None] * s * np.exp(l - np.where(np.isfinite(m), m, 0.0))).sum(0)
        with np.errstate(divide="ignore"): return m + np.log(np.abs(a)) + 1j * np.where(a < 0, np.pi, 0.0)
    return logpsi
