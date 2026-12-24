"""QMBL verifier host state of a conditioned propagator-backflow wave function with a two-body response:
    python op_verify.py score --state python:rbf_host_state.py:build --params state.npz ...
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. cbf_host.cpp is compiled on first use into $QMBL_BUILD_DIR,
else next to this file, else a temporary folder. The wave function is described in cbf.cpp and rbf.cpp."""
import ctypes, glob, hashlib, os, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
KEYS = ("Phi", "b", "f0", "fm", "hop", "kap", "ja", "prof", "w", "u", "v")

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C), ("KB", C), ("U", D), ("nn", VP), ("nbB", VP)] + [(k, VP) for k in KEYS] + [("t2", D), ("nd", VP)]      # t2, nd: only for local energies, unused here

class RPars(ctypes.Structure): _fields_ = [(k, VP) for k in ("g", "bPhi", "eta")] + [(k, C) for k in ("ns", "ncl", "nsh")] + [(k, VP) for k in ("nbS", "shS", "bk", "ycl", "dxy")] + [("ly", C), ("soft", D)]

def library():
    files = [os.path.join(HERE, f) for f in ("cbf_host.cpp", "cbf.cpp", "rbf.cpp")]
    if not os.path.exists(files[1]): files[1:] = [os.path.join(HERE, "..", "..", f) for f in ("cbf.cpp", "rbf.cpp")]
    blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""
    tag = hashlib.sha256(b"".join(open(f, "rb").read() for f in files) + (blas + cpu).encode()).hexdigest()[:16]
    folders = (os.environ.get("QMBL_BUILD_DIR"), HERE, os.path.join(tempfile.gettempdir(), f"rbf_host_{os.getuid()}"))
    for d in filter(None, folders):
        so = os.path.join(d, f"rbf_host_{tag}.so")
        if os.path.exists(so): return ctypes.CDLL(so)
        try:                                                  # the verifier mounts the state's folder read-only
            os.makedirs(d, exist_ok=True); tmp = f"{so}.{os.getpid()}"; open(tmp, "w").close()
        except OSError: continue
        subprocess.run(["g++", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared", "-fPIC", "-std=c++17", "-DRESPONSE",
                        "-I" + os.path.dirname(files[1]), files[0], blas, "-Wl,-rpath," + os.path.dirname(os.path.realpath(blas)), "-o", tmp], check=True)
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
    lib = library(); lib.host_new.restype = VP; d = np.load(params_path); lx, ly = map(int, d["geo"][:2]); L = lx * ly; x, y = np.divmod(np.arange(L), ly)
    site = lambda a, c: ((x + a) % lx) * ly + (y + c) % ly
    a = {k: np.ascontiguousarray(d[k], np.float64) for k in KEYS}
    a["nn"] = np.ascontiguousarray(np.stack([site(0, 1), site(0, -1), site(1, 0), site(-1, 0)], 1), np.int32)
    a["nbB"] = np.ascontiguousarray(np.stack([site(*s) for s in slots(lx, ly)], 1), np.int32)
    p = Pars(); p.L, p.N, p.KB, p.U = L, d["Phi"].shape[1], a["nbB"].shape[1], float(d["U"]); assert p.KB == len(d["b"])
    for k, v in a.items(): setattr(p, k, v.ctypes.data)
    h = VP(lib.host_new(ctypes.byref(p)))                     # copies the arrays
    # the response: operators smoothed by the free band (g on the annihilation side, b on the creation side), on every site and nearest-neighbour bond, by place in the stripe of period lam
    N, t2, tau, lam = p.N, float(d["t2"]), float(d["tau"]), int(d["geo"][2]); xy = np.stack([x, y], 1); k = xy * 2 * np.pi / np.array([lx, ly]); e = -2 * np.cos(k).sum(1) - 4 * t2 * np.cos(k).prod(1); o = np.sort(e); e = e - (o[N // 2 - 1] + o[N // 2]) / 2; ph = np.exp(1j * (xy @ k.T))
    f = lambda v: ((ph * np.exp(-tau * np.maximum(0, v))) @ ph.conj().T).real / L; dl = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)] + ([(1, 1), (-1, -1), (1, -1), (-1, 1)] if bool(d["diag"]) else []); sh = {(0, 0): 0, (1, 0): 1, (0, 1): 2, (1, 1): 3}; i32 = lambda q: np.ascontiguousarray(q, np.int32)
    r = dict(g=np.kron(np.eye(2), f(e)), bPhi=np.ascontiguousarray(np.kron(np.eye(2), f(-e)) @ a["Phi"]), eta=a["prof"], nbS=i32(np.stack([site(*s) for s in dl], 1)), shS=i32([sh[abs(s), abs(t)] for s, t in dl]), bk=i32([dl.index((-s, -t)) for s, t in dl]), ycl=i32(np.minimum(y % lam, lam - 1 - y % lam)), dxy=i32(dl))
    q = RPars(); q.ns, q.ncl, q.nsh, q.ly = len(dl), (lam + 1) // 2, 4 if bool(d["diag"]) else 3, ly; q.soft = float(d["soft"]) if "soft" in d else 0.0; coef = np.ascontiguousarray(d["coef"], np.float64); assert coef.size == q.ncl * q.nsh * 128
    for k, v in r.items(): setattr(q, k, v.ctypes.data)
    lib.host_response(h, ctypes.byref(q), coef.ctypes.data_as(VP), D(float(d["c0"])))
    def logpsi(x):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); out = np.empty((len(x), 2))
        lib.host_logpsi(h, ctypes.c_int64(len(x)), x.ctypes.data_as(VP), out.ctypes.data_as(VP)); return out[:, 0] + 1j * out[:, 1]
    def stats(): o = np.zeros(3, np.int64); lib.host_stats(h, o.ctypes.data_as(VP)); return o
    logpsi.stats = stats; return logpsi
