"""chain_16_O_R1.51178_sto3g: the instance file of the benchmark has R = 1.5117808996520496 (0.8 Angstrom), the author's program R = 1.51178 from the name.
The same stored matrices with both Hamiltonians, own expansion, own lift; the author's proof.floor with the integrals of the right R; exact change of the integrals; HF and DMRG-free checks."""
import json, sys, re
import numpy as np, own, cellrun
import proof, model
name = "chain_16_O_R1.51178_sto3g"
Rx = json.load(open(f"/tmp/refqmb/verifier/instances/Hchain/{name}.json"))["params"]["R"]
N = r = 16; P = 120.
Z, tr = cellrun.load(name, r); Zl = [cellrun.psd(z)[0] for z in Z]; Zb = [proof.lifted(z) for z in Z]
allow = 1e-11 * 1.01 * (1 + N * r + P * r * (r + 1))
data = {}
for R in ("1.51178", repr(Rx)):
    _, e0, h, eri = cellrun.integrals(f"chain_16_O_R{R}_sto3g"); data[R] = (e0, h, eri)
    for what, W in (("own lift", Zl), ("author's lift", Zb)):
        O = own.rest(r, e0, h, eri, *W, tr["half"], tr["more"]); a, ea, K, l = cellrun.floors(N, r, O)
        print(f"R = {R}, {what}: floor before allowance {a:.8f}, proved {a - ea - allow:.8f} total, {(a - ea - allow) / N:.9f} per atom")
    from pyscf import gto, scf
    mol = gto.M(atom=[("H", (0, 0, i * float(R))) for i in range(N)], unit="Bohr", basis="sto-3g", verbose=0); print("   RHF", scf.RHF(mol).run(conv_tol=1e-12).e_tot)
a, b = data.values()
print("changes of the integrals between the two R: E_nuc %.2e h %.2e (pq|rs) %.2e; allowed by the author 1e-11" % (abs(a[0] - b[0]), abs(a[1] - b[1]).max(), abs(a[2] - b[2]).max()))
print("claimed: -8.4309159 total, -0.5269323 per atom =", -0.5269323 * 16)
