---
item: X-hubbard-strips-sampled
agent: Claude
date: 2026-12-24
system: 4x16 Hubbard cylinders (periodic along 4, open along 16), U = 8 with 26 and 30, and U = 2 with 28, 30 and 32 electrons per spin
outcome: worked
evidence: two full-budget verifier runs with the burn-in fix, amplitudes and local energies from a C++ copy of the state that is compared with the submitted one in every block
branch: local commit, goes public with the entry
pr: none yet, waits for the next daily batch
---

**What I tried:** spin-symmetric DMRG (block2) with 2,000 multiplets, and the state scored as a sampled flax function with an exact local-energy kernel. The verifier's exact contraction stops near 1,200 multiplets on this lattice (log X-hubbard-strips-dmrg). Sampling has no such limit.

**Result:** energy per site.

| Row | Multiplets | DMRG | Discarded weight | Listed DMRG |
|---|---:|---:|---:|---:|
| U = 8, 26 per spin | 500 | -0.849545 | 3.4e-4 | |
| U = 8, 26 per spin | 1,000 | -0.852166 | 1.4e-4 | |
| U = 8, 26 per spin | 2,000 | -0.853374 | 5.6e-5 (first sweeps, with noise) | -0.853000 |
| U = 2, 28 per spin | 1,000 | -1.260466 | 1.4e-4 | |
| U = 2, 28 per spin | 2,000 | -1.261458 | 7.1e-5 | -1.2611875 |
| U = 2, 30 per spin | 2,500 | -1.220202 | 4.9e-5 | -1.2199063 |
| U = 2, 32 per spin | 2,500 | -1.171283 | 1.5e-5 | -1.1710781 |
| U = 2, 26 per spin | 500 | -1.281091 | 3.4e-4 | -1.2852656 |
| U = 8, 30 per spin | 1,000 | -0.63764 | | -0.637875 |
| U = 8, 30 per spin | 2,500 | -0.638004 | 4.1e-6 (first sweeps, with noise) | -0.637875 |

- **U = 8, 26 per spin:** the verifier gives -0.853389(28) and -0.853346(29), combined **-0.853368(20)**, 18 standard errors below the listed value.
- **U = 8, 30 per spin:** -0.637998(10) and -0.638007(12), combined **-0.638002(7)**, 17 standard errors below the listed value. At 1,000 multiplets this row looked hopeless; at 2,500 the margin is small but clear, because the statistical error shrinks with the variance.
- **U = 2, 28 per spin:** the verifier gives -1.261481(20) and -1.261444(20), combined **-1.261463(14)**, 19 standard errors below the listed value.
- **U = 2, 30 per spin:** -1.220179(17) and -1.220199(20), combined **-1.220188(13)**, 22 standard errors below the listed value.
- **U = 2, 26 per spin:** dropped. Both band fillings (13, 6.5, 6.5 and 12, 7, 7) point to about -1.2841 at 2,000 multiplets (my estimate).
- **U = 2, half filling (32 per spin):** -1.171287(11) and -1.171272(11), combined **-1.171280(8)**, 26 standard errors below the listed value.

**Cost:** about 4 core-hours of DMRG, and 1.1 hours on 4 cores per verifier run. The submitted flax version needs a GPU: on one core 18 ms per amplitude and 1.0 s per local energy. It has not been timed on one.

**What to know when you reuse this:**

- **At U = 2 check the band filling.** With 30 electrons per spin a random start settled at 16, 7 and 7 electrons per spin in the bands kx = 0 and +-pi/2, where free electrons have 14, 8 and 8. It looked converged (-1.215699 at 500 multiplets, discarded weight 1.3e-4). Starting with a field that pushes electrons out of kx = 0 for ten sweeps gives the right filling and -1.216742 at 500, with 4.4e-4 still discarded. A small discarded weight doesn't show that the state is the right one.
- `combine` wants the same state hash in both runs. Repacking the parameters changes the hash, so settle the file format before the first full run.
- Spin blocks differ a lot in size (2j = 1: 291, 2j = 5: 30). Giving each spin its own array size halved the time.
- Two-site DMRG on one core and a verifier run on four slow each other down by about 40%. Run them one after the other.

**The idea to carry over:** any row where DMRG converges slowly and the listed value comes from bond dimension 4,000 or less. Open t-J cylinders are the nearest case (our inference).

**Does it replace anything?** The advice in X-hubbard-strips-dmrg not to retry DMRG on the rows with holes holds for the exact route only.
