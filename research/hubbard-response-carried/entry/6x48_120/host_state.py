"""QMBL verifier host state: a propagator-backflow determinant times a two-body response,
    python op_verify.py score --state python:host_state.py:build --params state.npz ...
On a machine with a GPU that JAX can use, jax_host.py evaluates it there; otherwise fast_host.cpp does on all CPU cores (QMBL_STATE_BACKEND=jax or cpp
picks one). Both keep the matrices of the last configurations between calls to save time; a value agrees with one from scratch to about 1e-10 or better.
The C++ needs numpy (its wheel brings the OpenBLAS that is linked) and g++. fast_host.cpp is compiled on first use into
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

def gpu():
    """True where JAX sees a GPU. The verifier's own JAX has most of the card's memory by then, so this process takes what it needs step by step."""
    if not glob.glob("/dev/nvidia[0-9]*"): return False
    os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    try: import jax; return jax.default_backend() == "gpu"
    except Exception as e: print("no GPU for the state, using the CPU:", e, flush=True); return False

def on_gpu(params_path):
    import importlib.util; spec = importlib.util.spec_from_file_location("jax_host", os.path.join(_h, "jax_host.py")); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m.build(params_path)

def build(params_path):
    want = os.environ.get("QMBL_STATE_BACKEND"); f = None
    if want == "jax" or (not want and gpu()):
        try: f = on_gpu(params_path)
        except Exception as e:
            if want: raise
            print("the GPU version did not start, using the CPU:", e, flush=True)
    if f is not None and not want:        # four configurations with the C++ first: it takes over if the GPU version fails or disagrees
        L, N, g = f.L, f.m.N // 2, np.random.default_rng(0); x = np.zeros((4, 2 * L), np.int8)
        for r in x: r[g.permutation(L)[:N]] = 1; r[L + g.permutation(L)[:N]] = 1
        try:
            a, b = f(x), on_cpu(params_path)(x); ok = np.abs(a.real - b.real).max() < 1e-8 and np.abs(np.exp(1j * a.imag) - np.exp(1j * b.imag)).max() < 1e-8; print("GPU against C++: largest difference in log psi", np.abs(a.real - b.real).max(), flush=True)
        except Exception as e: ok = False; print("the GPU version failed:", e, flush=True)
        if not ok: f = None
    print("state backend:", "JAX" if f is not None else "C++", flush=True); return f if f is not None else on_cpu(params_path)

def on_cpu(params_path):
    lib = library(); lib.host_new.restype = VP; d = {k: v for k, v in np.load(params_path).items()}; p = Par(); keep = []
    def ptr(a, t): a = np.ascontiguousarray(a, t); keep.append(a); return a.ctypes.data
    L = int(d["L"]); p.L, p.N, p.K, p.KB, p.nf, p.nsh, p.U = L, int(d["N"]), d["nb"].shape[1], d["nbB"].shape[1], 1, int(d["nsh"]), float(d["U"]); p.ns, p.ncl = d["nbS"].shape[1], int(d["ncl"])
    for k in INTS + ("nbS", "shS", "ycl"): setattr(p, k, ptr(d[k], np.int32))
    for k in REALS: setattr(p, k, ptr(d[k], np.float64))
    p.shell, p.gf, p.bPf = p.shS, p.g, p.bPhi; coef = ptr(d["coef"], np.float64); h = VP(lib.host_new(ctypes.byref(p), VP(coef), D(float(d["c0"]))))
    def logpsi(x, _keep=keep):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); out = np.empty((len(x), 2)); lib.host_logpsi(h, ctypes.c_int64(len(x)), x.ctypes.data_as(VP), out.ctypes.data_as(VP)); return out[:, 0] + 1j * out[:, 1]
    return logpsi
