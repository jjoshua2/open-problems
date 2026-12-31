"""QMBL verifier host state of a conditioned propagator-backflow wave function:
    python op_verify.py score --state python:cbf_host_state.py:build --params state.npz ...
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. cbf_host.cpp is compiled on first use into $QMBL_BUILD_DIR,
else next to this file, else a temporary folder. The wave function is described in cbf.cpp. A parameter file with a pair function F gives the paired state of ppf.cpp."""
import ctypes, glob, hashlib, os, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
KEYS = ("Phi", "b", "f0", "fm", "hop", "kap", "ja", "prof", "w", "u", "v")

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C), ("KB", C), ("U", D), ("nn", VP), ("nbB", VP)] + [(k, VP) for k in KEYS] + [("t2", D), ("dg", VP)]      # t2, dg: diagonal hopping, only used for energies

def library(paired=False):
    files = [os.path.join(HERE, f) for f in ("cbf_host.cpp", "cbf.cpp") + (("ppf.cpp",) if paired else ())]
    if not os.path.exists(files[1]): files[1:] = [os.path.join(HERE, "..", "..", os.path.basename(f)) for f in files[1:]]
    blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""
    tag = hashlib.sha256(b"".join(open(f, "rb").read() for f in files) + (blas + cpu + " paired" * paired).encode()).hexdigest()[:16]
    folders = (os.environ.get("QMBL_BUILD_DIR"), HERE, os.path.join(tempfile.gettempdir(), f"cbf_host_{os.getuid()}"))
    for d in filter(None, folders):
        so = os.path.join(d, f"cbf_host_{tag}.so")
        if os.path.exists(so): return ctypes.CDLL(so)
        try:                                                  # the verifier mounts the state's folder read-only
            os.makedirs(d, exist_ok=True); tmp = f"{so}.{os.getpid()}"; open(tmp, "w").close()
        except OSError: continue
        subprocess.run(["g++", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared", "-fPIC", "-std=c++17", *(["-DPAIRED"] if paired else []),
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
    d = np.load(params_path); lib = library("F" in d); lib.host_new.restype = VP; lx, ly = map(int, d["geo"][:2]); L = lx * ly; x, y = np.divmod(np.arange(L), ly)
    site = lambda a, c: ((x + a) % lx) * ly + (y + c) % ly
    a = {k: np.ascontiguousarray(d[k], np.float64) for k in KEYS}
    a["nn"] = np.ascontiguousarray(np.stack([site(0, 1), site(0, -1), site(1, 0), site(-1, 0)], 1), np.int32)
    a["nbB"] = np.ascontiguousarray(np.stack([site(*s) for s in slots(lx, ly)], 1), np.int32)
    a["dg"] = np.ascontiguousarray(np.stack([site(s, t) for s in (1, -1) for t in (1, -1)], 1), np.int32)
    p = Pars(); p.L, p.N, p.KB, p.U = L, d["Phi"].shape[1], a["nbB"].shape[1], float(d["U"]); p.t2 = float(d["t2"]) if "t2" in d else 0.0; assert p.KB == len(d["b"])
    for k, v in a.items(): setattr(p, k, v.ctypes.data)
    F = np.ascontiguousarray(d["F"], np.float64) if "F" in d else None; assert F is None or F.shape == (2 * L, 2 * L)
    h = VP(lib.host_new(ctypes.byref(p), None if F is None else F.ctypes.data_as(VP)))                     # copies the arrays
    def logpsi(x):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); out = np.empty((len(x), 2))
        lib.host_logpsi(h, ctypes.c_int64(len(x)), x.ctypes.data_as(VP), out.ctypes.data_as(VP)); return out[:, 0] + 1j * out[:, 1]
    def stats(): o = np.zeros(3, np.int64); lib.host_stats(h, o.ctypes.data_as(VP)); return o
    logpsi.stats = stats; return logpsi
