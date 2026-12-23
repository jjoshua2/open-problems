"""QMBL verifier host state for the propagator-backflow states:  --state python:host_state.py:build --params state.npz
Needs g++ and NumPy's own OpenBLAS; the library is compiled on first use (build.sh)."""
import ctypes, os, subprocess, sys, numpy as np
_h = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _h)
def library():
    f = os.path.join(_h, "libhost.so")
    if not os.path.exists(f): subprocess.run(["bash", os.path.join(_h, "build.sh")], check=True, env=dict(os.environ, PY=sys.executable))
    l = ctypes.CDLL(f); l.host_new.restype = ctypes.c_void_p; return l
def build(params_path):
    import pbf
    lib = library(); st, _ = pbf.load(params_path); p = st.pars(); h = ctypes.c_void_p(lib.host_new(ctypes.byref(p))); L = st.geo.L
    def logpsi(x):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); out = np.empty((len(x), 2)); lib.host_logpsi(h, ctypes.c_int64(len(x)), x.ctypes.data_as(ctypes.c_void_p), out.ctypes.data_as(ctypes.c_void_p)); return out[:, 0] + 1j * out[:, 1]
    def stats(): o = np.zeros(3, np.int64); lib.host_stats(h, o.ctypes.data_as(ctypes.c_void_p)); return o
    logpsi.stats = stats; return logpsi
