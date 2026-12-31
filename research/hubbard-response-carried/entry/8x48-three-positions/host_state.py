"""QMBL verifier host state: the stripe state of one_position.py summed over three neighboring positions of its stripes,
    Psi(x) = psi(x) + sqrt(2) psi(T_1 x) + psi(T_2 x), T_b the shift of all electrons by b sites across the stripes.
    python op_verify.py score --state python:host_state.py:build --params state.npz ...
No parameters beyond those of psi. The idea and the weights 1, sqrt(2), 1 are from the three-position states of the 6x32 and 6x48 cells, the code from the 16x16 one.
one_position.py picks the GPU (jax_host.py) or the CPU (fast_host.cpp). Each position has its own copy, since a copy follows its Markov chains."""
import importlib.util, os, numpy as np
_h = os.path.dirname(os.path.abspath(__file__))

def build(params_path):
    spec = importlib.util.spec_from_file_location("one_position", os.path.join(_h, "one_position.py")); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    weights = np.load(params_path)["position_weights"]; copies = [m.build(params_path) for _ in weights]; lx, ly = 8, 48; L = lx * ly; assert int(np.load(params_path)["L"]) == L; w = weights[:, None]
    def logpsi(x):                                      # site = column * ly + row; a shift moves the last b rows of every column to the front
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); q = x.reshape(-1, 2, lx, ly); l = np.empty((len(w), len(x))); s = np.empty_like(l)
        for b, f in enumerate(copies):
            front, back = q[..., ly - b:], q[..., :ly - b]; z = np.asarray(f(np.ascontiguousarray(np.concatenate([front, back], -1)).reshape(-1, 2 * L))); l[b] = z.real; s[b] = np.where(np.cos(z.imag) < 0, -1.0, 1.0)
            s[b] *= 1 - 2.0 * ((front.sum(-1, dtype=int) * back.sum(-1, dtype=int)).sum((1, 2)) % 2)      # electrons put back in the order of their sites
        t = l.max(0); a = (w * s * np.exp(l - np.where(np.isfinite(t), t, 0.0))).sum(0)
        with np.errstate(divide="ignore"): return t + np.log(np.abs(a)) + 1j * np.where(a < 0, np.pi, 0.0)
    return logpsi
