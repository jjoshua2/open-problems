"""One number for carried response coefficients, on features of the start: scale.py state.npz features.npz response.npz [out.npz]. psi = psi0 (1 + s (q - <q>)), q = c.f; blocks of chains give the error, half the chains choose s and the others give the energy."""
import sys, numpy as np, ppf
z = np.load(sys.argv[2]); C = np.load(sys.argv[3])["coef"]; q, hq, e = z["f"].astype(float) @ C, z["fh"].astype(float) @ C, z["e"]; L = int(z["L"]); m = q.mean(); ch = z["ch"]; S = np.linspace(0, 2.5, 126)
def gain(k): Q, E = q[k] - m, e[k]; H = hq[k] - m * E; return (np.array([((1 + s * Q) * (E + s * H)).sum() / ((1 + s * Q) ** 2).sum() for s in S]) - E.mean()) / L
g = gain(slice(None)); b = np.array([gain(ch % 32 != j) for j in range(32)]); er = (31 * b.var(0)) ** .5; k = g.argmin(); h = [gain(ch % 2 == j) for j in (0, 1)]; print(f"<q> {m:.3f} spread {q.std():.3f}; gain at s = 1 {g[50]:.5f}({er[50]:.5f}), best s {S[k]:.2f} {g[k]:.5f}({er[k]:.5f}), held out {(h[1][h[0].argmin()] + h[0][h[1].argmin()]) / 2:.5f}")
if len(sys.argv) > 4: s = S[k]; ppf.load(sys.argv[1])[0].save(sys.argv[4], coef=s * C, c0=1 - s * m, x=z["x"], it=0)
