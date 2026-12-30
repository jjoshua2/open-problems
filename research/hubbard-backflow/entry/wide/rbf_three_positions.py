"""Verifier host state: the stripe state of rbf_host_state.py summed over three neighbouring positions of its stripes,
    Psi(x) = psi(x) + sqrt(2) psi(T_1 x) + psi(T_2 x), T_b the shift of all electrons by b sites across the stripes.
    python op_verify.py score --state python:rbf_three_positions.py:build --params state.npz ...
No parameters beyond those of psi. The idea and the weights are from the three-position states of 6x32, 6x48 and 16x16 (research-index, Q-22). One copy of the engine per position, since it follows the Markov chains."""
import importlib.util, os, numpy as np
WEIGHTS = np.sqrt([1.0, 2.0, 1.0])
def build(params_path):
    spec = importlib.util.spec_from_file_location("one_position", os.path.join(os.path.dirname(os.path.abspath(__file__)), "rbf_host_state.py")); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    copies = [m.build(params_path) for _ in WEIGHTS]; lx, ly = map(int, np.load(params_path)["geo"][:2]); L = lx * ly
    def parts(x):                                            # site = x * ly + y; the shift moves the last b rows of every column to the front
        q = np.ascontiguousarray(x, np.int8).reshape(-1, 2, lx, ly); l = np.empty((len(copies), len(q))); s = np.empty_like(l)
        for b, f in enumerate(copies):
            front, back = q[..., ly - b:], q[..., :ly - b]; z = f(np.concatenate([front, back], -1)); l[b] = z.real; s[b] = np.where(np.cos(z.imag) < 0, -1.0, 1.0)
            s[b] *= 1 - 2.0 * ((front.sum(-1, dtype=int) * back.sum(-1, dtype=int)).sum((1, 2)) % 2)      # electrons put back in the order of their sites
        return l, s
    def logpsi(x):
        l, s = parts(x); t = l.max(0); t = np.where(np.isfinite(t), t, 0.0); a = (WEIGHTS[:, None] * s * np.exp(l - t)).sum(0)
        with np.errstate(divide="ignore"): return t + np.log(np.abs(a)) + 1j * np.where(a < 0, np.pi, 0.0)
    logpsi.parts = parts; return logpsi
