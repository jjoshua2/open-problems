"""Is the weight between the plain determinants and the pair motion right?  psi = e^U (c + 1 + P) det det: energy at the best c, from <0|H|0>, <D|H|0>, <D|H|D> on the same samples (0: the state, D: without T, L, M).

    weight.py lattice N_up N_dn rs "engine ranges" state.txt samples.bin count"""
import subprocess, sys, tempfile
import numpy as np
from common import HERE

lattice, up, dn, rs, ranges, path, dump, M = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5].split(), sys.argv[6], sys.argv[7], int(sys.argv[8]); n = up + dn
d = np.fromfile(dump); d = d[:len(d) // (3 * n + 4) * (3 * n + 4)].reshape(-1, 3 * n + 4); M = min(M, len(d)); d = d[np.linspace(0, len(d) - 1, M).astype(int)]


def values(s):
    text = "\n".join(" ".join("%.17g" % a for a in x) for x in d[:, :3 * n])                     # ln |psi|, sign, local energy, 1 + P
    return np.array(subprocess.run([str(HERE.parents[2] / "engine/value"), lattice, str(up), str(dn), rs, *ranges, s], input=text, capture_output=True, text=True).stdout.split(), float).reshape(M, -1)


with tempfile.NamedTemporaryFile("w", suffix=".txt") as bare:
    bare.writelines(l for l in open(path) if l.split()[:1] not in (["T"], ["L"], ["M"])); bare.flush(); a, b = values(path), values(bare.name)
w = d[:, 3 * n + 1]; w = w / w.mean(); P = a[:, 3]; R = np.exp(b[:, 0] - a[:, 0]) * a[:, 1] * b[:, 1]; e0, eD = a[:, 2], b[:, 2]
print("samples", M, "mean of P %.3f" % (w * P).mean(), "energy %.6f, without T, L, M %.6f" % ((w * e0).mean() / n, (w * R * R * eD).mean() / (w * R * R).mean() / n))


def best(k):
    W = w * k; S = np.array([[W.mean(), (W * R).mean()], [(W * R).mean(), (W * R * R).mean()]]); h = (W * R * (e0 + eD)).mean() / 2
    e, v = np.linalg.eig(np.linalg.solve(S, np.array([[(W * e0).mean(), h], [h, (W * R * R * eD).mean()]]))); i = e.real.argmin(); return e.real[i] - (W * e0).mean() / W.mean(), (v[1, i] / v[0, i]).real


h = np.arange(M) * 16 // M; e, c = best(np.ones(M)); jack = np.array([best(h != q) for q in range(16)]); err = jack.std(0) * 15**.5
print("best c %.3f +- %.3f, energy change %.2f +- %.2f e-6 Ha per electron" % (c, err[1], e / n * 1e6, err[0] / n * 1e6))
