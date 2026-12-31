"""QMBL verifier host state: a paired conditioned-backflow state (Pfaffian) times a two-body response,
    python op_verify.py score --state python:host_state.py:build --params state.npz --chunk-size 32768 --host-chunk 65536 ...
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. host.cpp, prf.cpp and cbf.cpp, from this folder or the one above, are compiled on first use into
$QMBL_BUILD_DIR, else next to this file, else a temporary folder. The wave function is described at the top of prf.cpp and cbf.cpp. All tables of neighbours are in the parameter file."""
import ctypes, glob, hashlib, os, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
KEYS = ("Phi", "b", "f0", "fm", "hop", "kap", "ja", "prof", "w", "u", "v"); RKEYS = ("eta", "g", "b_")

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C), ("KB", C), ("U", D), ("nn", VP), ("nbB", VP)] + [(k, VP) for k in KEYS] + [("t2", D), ("dg", VP)]      # t2, dg: diagonal hopping, only used for energies
class RPar(ctypes.Structure): _fields_ = [(k, C) for k in ("ns", "nsh", "ncl")] + [(k, VP) for k in ("nbS", "shS", "ycl") + RKEYS]

def library():
    files = [os.path.join(HERE, f) for f in ("host.cpp", "prf.cpp", "cbf.cpp")]
    if not os.path.exists(files[1]): files = [os.path.join(HERE, "..", os.path.basename(f)) for f in files]
    blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""
    tag = hashlib.sha256(b"".join(open(f, "rb").read() for f in files) + (blas + cpu).encode()).hexdigest()[:16]
    folders = (os.environ.get("QMBL_BUILD_DIR"), HERE, os.path.join(tempfile.gettempdir(), f"prf_host_{os.getuid()}"))
    for d in filter(None, folders):
        so = os.path.join(d, f"prf_host_{tag}.so")
        if os.path.exists(so): return ctypes.CDLL(so)
        try:                                                  # the verifier mounts the state's folder read-only
            os.makedirs(d, exist_ok=True); tmp = f"{so}.{os.getpid()}"; open(tmp, "w").close()
        except OSError: continue
        subprocess.run(["g++", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared", "-fPIC", "-std=c++17",
                        "-I" + os.path.dirname(files[1]), files[0], blas, "-Wl,-rpath," + os.path.dirname(os.path.realpath(blas)), "-o", tmp], check=True)
        os.replace(tmp, so); return ctypes.CDLL(so)
    raise RuntimeError("no writable folder for the compiled library")

def build(params_path):
    d = {k: v for k, v in np.load(params_path).items()}; lib = library(); lib.host_new.restype = VP; keep = []
    def ptr(a, t): a = np.ascontiguousarray(a, t); keep.append(a); return a.ctypes.data
    L = int(d["L"]); p = Pars(); p.L, p.N, p.KB, p.U, p.t2 = L, int(d["N"]), d["nbB"].shape[1], float(d["U"]), float(d["t2"]); d["Phi"] = np.zeros((2 * L, p.N))      # the orbitals are not used, F is
    for k in ("nn", "nbB", "dg"): setattr(p, k, ptr(d[k], np.int32))
    for k in KEYS: setattr(p, k, ptr(d[k], np.float64))
    r = RPar(); r.ns, r.nsh, r.ncl = d["nbS"].shape[1], int(d["nsh"]), int(d["ncl"])
    for k in ("nbS", "shS", "ycl"): setattr(r, k, ptr(d[k], np.int32))
    for k in RKEYS: setattr(r, k, ptr(d[k], np.float64))
    h = VP(lib.host_new(ctypes.byref(p), VP(ptr(d["F"], np.float64)), ctypes.byref(r), VP(ptr(d["coef"], np.float64)), D(float(d["c0"]))))
    # P psi(x) = sum_g chi_g s_g(x) psi(g x): g moves site i to perm[g, i], s_g puts the moved electrons of each spin back in order (parity of the pairs that change order).
    # Every g keeps its own handle, so that the incremental updates of host.cpp see one chain each.
    perm, char = d["sym_perm"].astype(int), d["sym_char"].astype(float); assert (perm[0] == np.arange(L)).all()
    hs = [h] + [VP(lib.host_new(ctypes.byref(p), VP(ptr(d["F"], np.float64)), ctypes.byref(r), VP(ptr(d["coef"], np.float64)), D(float(d["c0"])))) for _ in perm[1:]]
    inv = [np.triu(q[:, None] > q[None], 1).astype(np.float32) for q in perm]
    def logpsi(x, _keep=keep):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); xf = x.astype(np.float32); l = np.empty((len(perm), len(x))); s = l.copy(); out = np.empty((len(x), 2))
        for k, (q, c, t, hk) in enumerate(zip(perm, char, inv, hs)):
            y = np.zeros_like(x); y[:, q] = x[:, :L]; y[:, L + q] = x[:, L:]; y = np.ascontiguousarray(y)
            lib.host_logpsi(hk, ctypes.c_int64(len(x)), y.ctypes.data_as(VP), out.ctypes.data_as(VP)); l[k] = out[:, 0]
            n = sum(((z @ t) * z).sum(1) for z in (xf[:, :L], xf[:, L:])); s[k] = c * np.where(out[:, 1] > 1, -1.0, 1.0) * (1 - 2 * (np.rint(n).astype(np.int64) & 1))
        m = l.max(0); m = np.where(np.isfinite(m), m, 0.0); v = (s * np.exp(l - m)).sum(0)
        with np.errstate(divide="ignore"): return m + np.log(np.abs(v) / len(perm)) + 1j * np.where(v < 0, np.pi, 0.0)
    def stats(): o = np.zeros(3, np.int64); lib.host_stats(h, o.ctypes.data_as(VP)); return o
    logpsi.stats = stats; return logpsi
