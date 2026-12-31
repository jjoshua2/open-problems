"""(1) Two electrons, all matrices zero: the floor must EQUAL the exact energy (tests N(N-1)/2, N-1, the pairs p = q, singlet against triplet).
(2) Chains of 4, 6, 8 atoms: matrices from the author's search (copy in /tmp/hcref), floor from the own program own.py, exact energies of all S_z sectors from pyscf's full CI on own integrals.
A wrong factor anywhere would push such nearly tight floors above the exact energy."""
import sys
sys.path.insert(0, "/tmp/hcref"); sys.dont_write_bytecode = True
import numpy as np, own
import re
from pyscf import gto, fci
import model, solve, certify, proof
import importlib.util
spec = importlib.util.spec_from_file_location("cellrun", "/home/user/open-problems/research/proved-bounds/hydrogen-chains/breaker/cellrun.py")
src = open(spec.origin).read().replace('sys.path.insert(0, "/home/user/open-problems/research/proved-bounds/hydrogen-chains")', "pass")
cr = type(sys)("cr"); exec(compile(src.split('if __name__')[0], "cellrun", "exec"), cr.__dict__)
ex = lambda h, eri, r, u, d, e0: fci.direct_spin1.kernel(h, eri, r, (u, d), ecore=e0, conv_tol=1e-12, max_cycle=500)[0]
for name in ("chain_6_O_R1.8_sto6g", "chain_8_O_R1_sto6g"):
    _, e0, h, eri = cr.integrals(name); r = len(h)
    z = lambda n: np.zeros((n, n))
    o = [z(r * (r + 1) // 2), z(r * (r - 1) // 2), z(r * r), z(r * r)]
    c, k = proof.collect(2, e0, h, eri, *o); m = [np.linalg.eigvalsh((M + M.T) / 2)[0] for M in proof.pair_matrices(k.x)]
    O = own.hamiltonian(r, e0, h, eri); K, _ = own.twobody(O, 2)
    print(f"{name} integrals, 2 electrons: exact singlet {ex(h, eri, r, 1, 1, e0):.9f} triplet {ex(h, eri, r, 2, 0, e0):.9f}; const + least eigenvalue, author {float(c.x) + m[0]:.9f} {float(c.x) + m[1]:.9f}, own {O.C + np.linalg.eigvalsh((K + K.T) / 2)[0]:.9f}", flush=True)
quiet = lambda *a, **k: None
for n in (4, 6, 8):
    for R in ("1", "1.8", "3.6"):
        name = f"chain_{n}_O_R{R}_sto6g"
        N, e0, h, eri = cr.integrals(name); r = n
        E = [ex(h, eri, n, u, n - u, e0) for u in range(n // 2, n + 1)]
        P = model.Relaxation(N, e0, h, eri, np.arange(r)[::-1], np.ones(r, int), (4, 7), quiet)
        S = solve.Solver(P, .3); S.run(200, log=quiet); S.change(.1); z, lam = S.run(300, w=S.w, log=quiet)
        z, lam = S.polish(z, lam, 20)
        Z = P.whole(S.split(S.positive(z))); tr = certify.lists(P.blocks)
        O = own.rest(r, e0, h, eri, *(cr.psd(x)[0] for x in Z), tr["half"], tr["more"]); a, ea, K, l = cr.floors(N, r, O)
        print(f"{name}: exact {E[0]:.8f} (all S_z: {' '.join(f'{x:.5f}' for x in E)}); own floor {a - ea:.8f}, below by {E[0] - a:.2e} = {100 * (E[0] - a) / abs(E[0]):.4f}%  {'OK' if a < min(E) else 'VIOLATED'}", flush=True)
