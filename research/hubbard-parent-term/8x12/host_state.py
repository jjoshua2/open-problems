"""QMBL verifier host state: a paired conditioned-backflow state psi0 (Pfaffian) times [two-body response + ce E0], E0 the local energy of psi0,
that is, the response state plus ce H psi0.
    python op_verify.py score --state python:host_state.py:build --params state.npz --chunk-size 32768 --host-chunk 65536 ...
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. ehost.cpp, hop.h, prf.cpp and cbf.cpp, from this folder or the one above, are compiled on first use into
$QMBL_BUILD_DIR, else next to this file, else a temporary folder. The wave function is described at the top of prf.cpp and cbf.cpp. All tables of neighbours are in the parameter file."""
import ctypes, glob, hashlib, os, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
KEYS = ("Phi", "b", "f0", "fm", "hop", "kap", "ja", "prof", "w", "u", "v"); RKEYS = ("eta", "g", "b_"); SIGNS = ("sB", "sn", "sd")

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C), ("KB", C), ("U", D), ("nn", VP), ("nbB", VP)] + [(k, VP) for k in KEYS] + [("t2", D), ("dg", VP)] + [(k, VP) for k in SIGNS]      # t2, dg: diagonal hopping, only used for energies; SIGNS: hops across an antiperiodic edge, absent on periodic cells
class RPar(ctypes.Structure): _fields_ = [(k, C) for k in ("ns", "nsh", "ncl")] + [(k, VP) for k in ("nbS", "shS", "ycl") + RKEYS]

def library():
    files = [os.path.join(HERE, f) for f in ("ehost.cpp", "prf.cpp", "cbf.cpp", "hop.h")]
    if not os.path.exists(files[1]): files = [os.path.join(HERE, "..", os.path.basename(f)) for f in files]
    blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""
    tag = hashlib.sha256(b"".join(open(f, "rb").read() for f in files) + (blas + cpu).encode()).hexdigest()[:16]
    folders = (os.environ.get("QMBL_BUILD_DIR"), HERE, os.path.join(tempfile.gettempdir(), f"eprf_host_{os.getuid()}"))
    for d in filter(None, folders):
        so = os.path.join(d, f"eprf_host_{tag}.so")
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
    for k in KEYS + tuple(q for q in SIGNS if q in d): setattr(p, k, ptr(d[k], np.float64))
    r = RPar(); r.ns, r.nsh, r.ncl = d["nbS"].shape[1], int(d["nsh"]), int(d["ncl"])
    for k in ("nbS", "shS", "ycl"): setattr(r, k, ptr(d[k], np.int32))
    for k in RKEYS: setattr(r, k, ptr(d[k], np.float64))
    h = VP(lib.host_new(ctypes.byref(p), VP(ptr(d["F"], np.float64)), ctypes.byref(r), VP(ptr(d["coef"], np.float64)), D(float(d["c0"])), D(float(d["ce"]))))
    def logpsi(x, _keep=keep):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); out = np.empty((len(x), 2))
        lib.host_logpsi(h, ctypes.c_int64(len(x)), x.ctypes.data_as(VP), out.ctypes.data_as(VP)); return out[:, 0] + 1j * out[:, 1]
    def stats(): o = np.zeros(3, np.int64); lib.host_stats(h, o.ctypes.data_as(VP)); return o
    logpsi.stats = stats; return logpsi
