"""QMBL verifier host state: a conditioned propagator-backflow wave function psi times a factor of its own local energy,
    Psi = psi exp(-t a u) (1 - t (1 - a) u),  u = E_L - m,  a = 1 / (1 + (R / q)^2),  R = sum over moves |H(x,x') psi(x') / psi(x)|^2,
with m (total), q and t stored in the parameter file.
    python op_verify.py score --state python:host_state.py:build --params state.npz ...
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. cbf.cpp, which holds psi and E_L, is compiled on first use into
$QMBL_BUILD_DIR, else next to this file, else a temporary folder."""
import ctypes, glob, hashlib, os, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
KEYS = ("Phi", "b", "f0", "fm", "hop", "kap", "ja", "prof", "w", "u", "v")

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C), ("KB", C), ("U", D), ("nn", VP), ("nbB", VP)] + [(k, VP) for k in KEYS] + [("t2", D), ("dg", VP)]      # t2, dg: diagonal hopping, only used for energies

def library():
    files = [os.path.join(HERE, "cbf.cpp")]
    if not os.path.exists(files[0]): files[0] = os.path.join(HERE, "..", "..", "cbf.cpp")
    blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""
    tag = hashlib.sha256(b"".join(open(f, "rb").read() for f in files) + (blas + cpu).encode()).hexdigest()[:16]
    folders = (os.environ.get("QMBL_BUILD_DIR"), HERE, os.path.join(tempfile.gettempdir(), f"cbf_factor_{os.getuid()}"))
    for d in filter(None, folders):
        so = os.path.join(d, f"cbf_factor_{tag}.so")
        if os.path.exists(so): return ctypes.CDLL(so)
        try:                                                  # the verifier mounts the state's folder read-only
            os.makedirs(d, exist_ok=True); tmp = f"{so}.{os.getpid()}"; open(tmp, "w").close()
        except OSError: continue
        subprocess.run(["g++", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared", "-fPIC", "-std=c++17",
                        files[0], blas, "-Wl,-rpath," + os.path.dirname(os.path.realpath(blas)), "-o", tmp], check=True)
        os.replace(tmp, so); return ctypes.CDLL(so)
    raise RuntimeError("no writable folder for the compiled library")

def slots(lx, ly, r=4):
    """displacements within r steps, nearest first; slot 0 is the site itself, 1 to 4 its neighbours"""
    o = {}
    for a in range(-lx // 2, lx // 2 + 1):
        for c in range(-ly // 2, ly // 2 + 1):
            k, m = (a % lx, c % ly), abs(a) + abs(c)
            if m <= r and (k not in o or m < o[k][0]): o[k] = (m, abs(a), a, c)
    return [k for k, _ in sorted(o.items(), key=lambda t: t[1])]

def build(params_path):
    lib = library(); d = np.load(params_path); lx, ly = map(int, d["geo"][:2]); L = lx * ly; x, y = np.divmod(np.arange(L), ly)
    site = lambda a, c: ((x + a) % lx) * ly + (y + c) % ly
    a = {k: np.ascontiguousarray(d[k], np.float64) for k in KEYS}
    a["nn"] = np.ascontiguousarray(np.stack([site(0, 1), site(0, -1), site(1, 0), site(-1, 0)], 1), np.int32)
    a["nbB"] = np.ascontiguousarray(np.stack([site(*s) for s in slots(lx, ly)], 1), np.int32)
    a["dg"] = np.ascontiguousarray(np.stack([site(s, t) for s in (1, -1) for t in (1, -1)], 1), np.int32)
    p = Pars(); p.L, p.N, p.KB, p.U = L, d["Phi"].shape[1], a["nbB"].shape[1], float(d["U"]); p.t2 = float(d["t2"]) if "t2" in d else 0.0; assert p.KB == len(d["b"])
    for k, v in a.items(): setattr(p, k, v.ctypes.data)
    m, q, t = (float(d[k]) for k in ("m", "q", "t")); ptr = lambda z: z.ctypes.data_as(VP); none = [None] * 9
    def logpsi(x):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); _, i, back = np.unique(np.packbits(x > 0, axis=1), axis=0, return_index=True, return_inverse=True)     # NetKet pads with repeated configurations
        x = x[i]; n = len(x); c = np.ascontiguousarray(x[:, L:] + 2 * x[:, :L], np.int8)      # NetKet's order: down first
        e, l, r = np.zeros(n), np.zeros(n), np.zeros(n); sg = np.zeros(n, np.int32); lib.crr(ptr(r)); lib.ceval(ctypes.byref(p), C(n), ptr(c), ptr(e), ptr(l), ptr(sg), C(0), *none, None); lib.crr(None)
        u = e - m; b = 1 / (1 + (r / q) ** 2); k = 1 - t * (1 - b) * u; return (l - t * b * u + np.log(np.abs(k)) + 1j * np.pi * ((sg < 0) ^ (k < 0)))[back.ravel()]
    logpsi.keep = (a, p); return logpsi
