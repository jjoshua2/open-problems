import os
os.environ.setdefault("JAX_ENABLE_X64", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys, json, importlib.util
import numpy as np
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/workspace/hubbard/verifier")
from qrec_verify import continuum as C

CELLS = {1: ("states/rs1_state.py", "states/rs1_params.npz", 1.0),
         5: ("states/rs5_state.py", "states/rs5_params.npz", 5.0)}
N = 66; NUP = 33

def load_state(rs):
    sf, pf, r = CELLS[rs]
    spec = importlib.util.spec_from_file_location(f"st{rs}", os.path.join(H, sf))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    inst = {"model": "HEG3D", "lattice": "sc", "params": {"N_up": 33, "N_dn": 33, "rs": r, "twist": "Gamma"}}
    params = {k: np.asarray(v) for k, v in np.load(os.path.join(H, pf)).items()}
    L = (N * 4 * np.pi / 3) ** (1 / 3) * r
    return m.build(inst), params, L

def copy_params(p):
    return {k: np.array(v, dtype=float) if np.asarray(v).dtype.kind == "f" else np.array(v) for k, v in p.items()}

def project(p, L):
    """minimal Euclidean projection of (a0,a1) of eta_par onto a1 = 6 a0 / L = 3 a0 / Lc."""
    q = copy_params(p); a = q["eta_par"]; Lc = L / 2
    g = np.array([3 * Lc ** 2, -Lc ** 3])
    lam = (g[0] * a[0] + g[1] * a[1]) / (g @ g)
    a[0] -= lam * g[0]; a[1] -= lam * g[1]
    return q

def eta_fun(c, L):
    Lc = L / 2
    return lambda r: np.where(r < Lc, (r - Lc) ** 3 * sum(c[l] * r ** l for l in range(len(c))), 0.0)

def eta_slope0(c, L, h=1e-4):
    """central finite difference of eta at r=0 using even extension eta(-r)=eta(r)? Not assumed:
    use one-sided 4th-order stencil on [0, 4h]."""
    f = eta_fun(c, L)
    r = h * np.arange(0, 5)
    # derivative at 0 from forward stencil: (-25 f0 + 48 f1 - 36 f2 + 16 f3 - 3 f4) / (12 h)
    y = f(r)
    return (-25 * y[0] + 48 * y[1] - 36 * y[2] + 16 * y[3] - 3 * y[4]) / (12 * h)
