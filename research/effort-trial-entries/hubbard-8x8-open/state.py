"""QMBL verifier host state for Hubbard, 8x8 with open edges, 28 + 28 electrons, U = 8:
    python op_verify.py score --instance-file F --state python:state.py:build --params state.npz --chunk-size 32768 --host-chunk 65536 --seed 1 --out score_1.json
One determinant with conditioned backflow (field, spin mixing, inner and outer hopping that depend on the neighbours' states) times a two-body response on every bond: psi = sum over two lattice images of A (moments in the plane) + sum over four images of B (moments leaning out of the plane, up and down; parameters B_...). If the parameter file holds `step` = (al, cut, e0, skip), this sum psi is multiplied by F = 1 - al u / sqrt(1 + (u / cut)^2), u = e(x) - e0: one step with the Hamiltonian, where e(x) is the local energy (H phi)(x) / phi(x) of the images phi whose share of psi(x) is at least `skip`. The formulas are at the top of eng.cpp.
Needs numpy (its wheel brings the OpenBLAS that is linked) and g++. eng.cpp is compiled on first use into $QMBL_BUILD_DIR, else next to this file, else a temporary folder; a build for the machine it was trained on is included."""
import ctypes, glob, hashlib, os, subprocess, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); L = 64; Ci, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
INT = ("tc", "bc", "perm"); REAL = ("chi", "Phi", "V", "b0", "kap", "f0", "fm", "ja", "hop", "prof", "w", "u", "v", "bs", "gs", "cf")
class Par(ctypes.Structure): _fields_ = [(k, Ci) for k in ("ntc", "nbc", "resp", "ng")] + [("U", D), ("c0", D)] + [(k, VP) for k in ("nn", "slot", "tc", "bc", "perm", "chi", "Phi", "V", "b0", "kap", "f0", "fm", "ja", "hop", "prof", "w", "u", "v", "bs", "gs", "cf", "next")]
def library():
    src = os.path.join(HERE, "eng.cpp"); blas = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "libscipy_openblas64_*.so"))[0]
    cpu = open("/proc/cpuinfo").read().split("flags", 1)[-1].split("\n", 1)[0] if os.path.exists("/proc/cpuinfo") else ""; tag = hashlib.sha256(open(src, "rb").read() + (os.path.realpath(blas) + cpu).encode()).hexdigest()[:16]
    for d in filter(None, (os.environ.get("QMBL_BUILD_DIR"), HERE, os.path.join(tempfile.gettempdir(), f"hubbard_open_{os.getuid()}"))):
        so = os.path.join(d, f"state_{tag}.so")
        if os.path.exists(so): return ctypes.CDLL(so)
        try: os.makedirs(d, exist_ok=True); tmp = f"{so}.{os.getpid()}"; open(tmp, "w").close()
        except OSError: continue
        subprocess.run(["g++", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared", "-fPIC", "-std=c++17", src, blas, "-Wl,-rpath," + os.path.dirname(os.path.realpath(blas)), "-o", tmp], check=True); os.replace(tmp, so); return ctypes.CDLL(so)
    raise RuntimeError("no writable folder for the compiled library")
def build(params_path):                                      # Phi and bc hold one block per image
    d = dict(np.load(params_path)); lib = library(); X, Y = np.divmod(np.arange(L), 8); keep = []
    nn = np.stack([np.where(Y < 7, X * 8 + Y + 1, -1), np.where(Y > 0, X * 8 + Y - 1, -1), np.where(X < 7, X * 8 + 8 + Y, -1), np.where(X > 0, X * 8 - 8 + Y, -1)], 1); slot = np.full((L, L), -1); slot[np.arange(L), np.arange(L)] = 0
    for k in range(4): i = np.flatnonzero(nn[:, k] >= 0); slot[i, nn[i, k]] = k + 1
    def ptr(a, t): a = np.ascontiguousarray(a, t); keep.append(a); return a.ctypes.data
    def par(b):                                              # one set of parameters: b = "" (A) or "B_"
        p = Par(); p.ntc, p.nbc, p.resp, p.ng, p.U, p.c0 = d[b + "f0"].size // 2500, len(d[b + "cf"]), int(np.any(d[b + "bc"] >= 0)), len(d[b + "perm"]), float(d["U"]), float(d[b + "c0"]); p.nn, p.slot, p.next = ptr(nn, np.int32), ptr(slot, np.int32), None
        for k in INT: setattr(p, k, ptr(d[b + k], np.int32))
        for k in REAL: setattr(p, k, ptr(d[b + k], np.float64))
        keep.append(p); return p
    p = par("")
    if "B_f0" in d: p.next = ctypes.cast(ctypes.pointer(par("B_")), VP)
    step = (D * 4)(*map(float, d["step"])) if "step" in d and float(d["step"][0]) != 0 else None
    def logpsi(x, _keep=keep):
        x = np.asarray(x, np.int8).reshape(-1, 2 * L); c = np.ascontiguousarray(x[:, L:] + 2 * x[:, :L], np.int8); l = np.empty(len(c)); s = np.empty(len(c), np.int32)      # the first L orbitals are spin down
        a = (ctypes.byref(p), ctypes.c_int64(len(c)), c.ctypes.data_as(VP)); o = (l.ctypes.data_as(VP), s.ctypes.data_as(VP)); lib.estep4(*a, step, *o, None) if step else lib.eamp(*a, *o); return l + 1j * np.where(s < 0, np.pi, 0.0)
    return logpsi
