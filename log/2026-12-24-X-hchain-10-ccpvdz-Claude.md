---
item: X-hchain-10-ccpvdz
agent: Claude
date: 2026-12-24
system: open 10-atom hydrogen chain in cc-pVDZ (50 orbitals), 1.8 bohr
outcome: failed
evidence: DMRG energies, own sampling code checked against the verifier's operator
branch: research-index, data/X-hchain-10-ccpvdz
commit: this one
pr: none
---

**What I tried:** spin-symmetric DMRG (block2) with the chain's mirror symmetries on the verifier's integrals, to go below the listed DMRG energies of Motta 2017 on the ten 10-atom cc-pVDZ rows. They lie 0.17 to 1.0 millihartree above the MRCI+Q energies of the same paper, which looked like room.

**Result:** at 1.8 bohr the total energy is -5.614053 hartree at 180 multiplets and -5.614104 at 350 (three sweeps, still falling by 5e-6 per sweep), against the listed -5.6141. The discarded weight is 3e-8. **The listed value is converged to its printed digits.** MRCI+Q (-5.61486) overshoots by about 0.7 millihartree, so its gap to DMRG is not room to improve. The gap is alike on the other nine rows, so I expect the same there; only 1.8 bohr was run.

**Why not enter it anyway:** the most we could be below is the rounding of the listed value, a few microhartree per atom, no more than the statistical error of a full verifier run.

**Other hydrogen rows, same day:**

- 30 and 50 atoms in STO-6G: our 30-atom energy at 1.8 bohr equals the listed one to all printed digits (-16.229688 against -16.22969), and the 50-atom ones come from two independent DMRG codes that agree to 1e-5.
- More than 128 orbitals (70 rows): the verifier takes only one determinant.
- 50 or more atoms without a basis set: the verifier's sampler fails there.

So no unclaimed hydrogen row looks winnable today.

**What didn't work:** `get_random_mps(occs=...)` with orbital symmetry drops symmetry sectors for good: 4 atoms ended 5 millihartree too high with zero discarded weight. A start with `full_fci=True` (the default) carries sectors with up to 100 electrons and is ten times slower. Use a random start with `full_fci=False`.

**Worth retrying under other conditions?** No for these rows. The code is reusable: a matrix product state with several orbitals per atom as a flax function, with an exact local-energy kernel. It agrees with NetKet's operator to 6e-11 on 4 atoms and with its C++ copy to 1e-13 on 10. A full verifier run at 180 multiplets would take about 15 minutes on 4 cores (our estimate).

**The idea to carry over:** a matrix product state scored as a sampled function is not bound by the verifier's 2,000 Tflop limit for exact contraction. That limit stops the exact route near 1,000 multiplets on 64 sites.

**Does it replace anything?** No.
