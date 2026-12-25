"""Cells with one open direction: the certificates box4_* of ../fermions on the 4 x 32 and 4 x 16 tori (and turned by 90 degrees).
Z(k) = sum_r Z(r) e^(ikr) must be positive at every momentum of these tori; the stored Z(r) are read with the author's loader (copy in /tmp/brk_c, whose
operator identity the referee of ../fermions confirmed).  Writes po_values.json: torus -> {certificate: [value, mu, n0]}."""
import json, os, pickle, sys
import numpy as np
sys.path.insert(0, "/tmp/brk_c"); os.chdir("/tmp/brk_c"); sys.dont_write_bytecode = True
import certify, proof
out = {}
for name in ("box4_U8_n0875", "box4_U8_n1"):
    q, P, z, lam = certify.load(name); C = proof.Certificate(q, P, z, lam); res = pickle.load(open(f"/tmp/brk_c/{name}.res", "rb"))
    for a, b in ((4, 32), (4, 16)):
        low = np.inf; count = 0
        for L in ((a, b), (b, a)):
            for m1 in range(L[0]):
                for m2 in range(L[1]):
                    k = 2 * np.pi * np.array([m1 / L[0], m2 / L[1]]); count += 1
                    for i, bl in enumerate(P.blocks):
                        M = C.full[i] @ np.exp(1j * (np.asarray(bl.shifts) @ k))
                        if bl.one and m1 == m2 == 0:
                            R = np.zeros((len(M) + 1,) * 2, complex); R[1:, 1:] = M; R[0, 0] = z[i][bl.kept] * bl.star[0]; R[0, 1:] = R[1:, 0] = z[i][bl.kept + 1:]; M = R
                        assert abs(M - M.conj().T).max() < 1e-9; low = min(low, np.linalg.eigvalsh(M)[0])
        val = res[1]["const"] - res[1]["left"]
        print(f"{name} on {a} x {b}: least eigenvalue at {count} momenta {low:.3e}; value {C.value:.9f} (author), {val:.9f} (referee of ../fermions), slope {float(lam[0]):.7f}, density {q['density']}", flush=True)
        assert low > 0; out.setdefault(f"{a}x{b}", {})[name] = [min(C.value, val), float(lam[0]), float(q["density"])]
json.dump(out, open("/home/user/open-problems/research/proved-bounds/entropy-fermions/breaker/po_values.json", "w"), indent=1)
