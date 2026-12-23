"""QMBL verifier host state of a propagator-backflow wave function:
    python op_verify.py score --state python:host_state.py:build --params state.npz ...
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. pbf_host.cpp is compiled on first use into
$QMBL_BUILD_DIR, else next to this file, else a temporary folder. The wave function is described in pbf_host.cpp."""
import ctypes, glob, hashlib, os, subprocess, tempfile, numpy as np
_h = os.path.dirname(os.path.abspath(__file__)); C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p; KEYS = ("B", "h0", "h", "w", "u", "v", "t0", "t", "e0", "e", "cn")
class Pars(ctypes.Structure): _fields_ = [("L", C), ("N", C * 2), ("K", C), ("KB", C), ("mix", C), ("U", D), ("nn", VP), ("nb", VP), ("nbB", VP), ("Phi", VP * 2)] + [(k, VP) for k in KEYS]

def library():
    src = os.path.join(_h, "pbf_host.cpp"); blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""
    tag = hashlib.sha256(open(src, "rb").read() + blas.encode() + cpu.encode()).hexdigest()[:16]
    for d in filter(None, (os.environ.get("QMBL_BUILD_DIR"), _h, os.path.join(tempfile.gettempdir(), f"pbf_host_{os.getuid()}"))):
        f = os.path.join(d, f"pbf_host_{tag}.so")
        if os.path.exists(f): return ctypes.CDLL(f)
        try:
            os.makedirs(d, exist_ok=True); t = f + f".{os.getpid()}"; open(t, "w").close()      # the verifier mounts the state's folder read-only
            subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared", "-fPIC", "-std=c++17", src, blas, "-Wl,-rpath," + os.path.dirname(os.path.realpath(blas)), "-o", t], check=True); os.replace(t, f); return ctypes.CDLL(f)
        except OSError: continue
    raise RuntimeError("no writable folder for the compiled library")

def build(params_path):
    lib = library(); lib.host_new.restype = VP; d = np.load(params_path); L = int(d["L"]); p = Pars(); keep = []
    def ptr(a, t): a = np.ascontiguousarray(a, t); keep.append(a); return a.ctypes.data
    p.L = L; p.N[0], p.N[1] = map(int, d["N"]); p.K, p.KB, p.mix, p.U = d["nb"].shape[1], d["nbB"].shape[1], int(d["mix"]), float(d["U"])
    for k in ("nn", "nb", "nbB"): setattr(p, k, ptr(d[k], np.int32))
    p.Phi[0], p.Phi[1] = ptr(d["Phi_up"], np.float64), ptr(d["Phi_dn"], np.float64)
    for k in KEYS: setattr(p, k, ptr(d[k], np.float64))
    h = VP(lib.host_new(ctypes.byref(p)))          # copies the arrays
    def logpsi(x):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); out = np.empty((len(x), 2)); lib.host_logpsi(h, ctypes.c_int64(len(x)), x.ctypes.data_as(VP), out.ctypes.data_as(VP)); return out[:, 0] + 1j * out[:, 1]
    return logpsi
