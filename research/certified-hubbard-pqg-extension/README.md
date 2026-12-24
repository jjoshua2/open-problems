# Original extension of detochenko's finite Hubbard PQG + local three-body dual

**Result: E0/64 ≥ −33891/40000 = −0.847275** for the 8×8 periodic nearest-neighbor Hubbard torus at t=1, U=8, 28↑+28↓. Exact independent raw lower fraction is `−25777146343673791206287054338285/30423614405477505635920876929024` (approximately −0.8472742916118751). This improves the strongest reproduced pending external lower `−169673/200000 = −0.848365` by **+0.001090/site**. The separate upper from our prior v3/v4 is unchanged (−0.643652). The strongest independent pending *upper* belongs to another author (PR #349888, reported −0.68782610); no upper improvement claimed here. The problem is not solved to target 0.001 width. No external submission made in this working directory.

## Attribution and precise original change

The PQG relaxation, symmetry-orbit variables, existing local moment matrices, equation-of-motion constraints, and numerical ADMM solver are from **detochenko**, public [LeftToSolve PR #346726](https://github.com/lefttosolve2/open-math-agents/pull/346726), head `233385b42ab8b2674d3e3724f8315071903efe11`, source blob `ca1b7e106f633520c9e577363dd4fabe32c18a07`, Apache-2.0 license. We retain the original source in the sibling attributed [audit archive](https://github.com/jjoshua2/open-problems/tree/89ad69fad3462bfe15ac692e0f2b94c0c22416e0/research/certified-hubbard-external-346726), with LICENSE and NOTICE, and independently reproduced its strongest lower by exact arithmetic. Full credit for that original method and bound remains with its author. Our new contribution is the following enlargement of the feasible-state constraints and independently certified improved witness, not a relabeling of the previous external result.

Original local operator list includes the central annihilator c0↑, plus spin-covariant three-body operators associated with (a,b) entries (d,d), (0,d), (d,0), and (0,0) for displacements d with |d|²≤5. Add all **12 ordered distinct nearest-neighbor pairs** (a,b), with a,b∈{(1,0),(−1,0),(0,1),(0,−1)}, a≠b. These are absent from the original list. The additional operators are Σ_s c†_(a s)c_(b s)c_(0↑) (spin-1/2 family) and c†_(a↓)c_(b↑)c_(0↑) (spin-3/2 component family). Their both-order Gram matrices O†O and OO† are necessarily positive semidefinite for all physical states; after Fourier transform at each finite-torus momentum and symmetry grouping, they are equally valid constraints as the old ones. The 12 pairs are closed under D4; the original spin-invariant normal-ordering routine handles their exact CAR signs and spin algebra. Block sizes become 74/74/32/32 (old 62/62/20/20), 43,104 local variables (old 23,021), 942 equalities (old 702), with unchanged 9,195 global momentum variables. The upper and numerical variational states are unrelated to the lower certificate.

## Bounded optimization and exact validation

Single cloud CPU. `extension.py` uses the original ADMM updates with resumable state. 300 steps underconverged (dual proposal −0.9990757); 1300 steps gave −0.8493431, not better than original; complete matched 2500-step schedule gave approximate primal energy −0.847143573 and tentative float dual −0.8472739659. These are not certified solely from convergence. Setup ~36–40s, ~0.08s per iteration, peak ~635 MiB. Logs preserve all failed intermediate stages. `dual_ext_2500.npz` is the actual selected extended witness, and `solver_state.npz` is the final resumable state (not needed to verify).

`independent_extension.py dual_ext_2500.npz` rebuilds the extended exact operator enumeration and independently verifies dyadic dual multipliers by exact integer/radical arithmetic; proof structure same as our attributed independent audit. No ADMM correctness or convergence enters the bound. It returns the exact Fraction recorded in `independent_result.json`; outward six-decimal floor is −33891/40000. Exact verification 52.85s, max RSS 482196 KiB. Mathematical details in the standalone evidence README. No further large optimization launched.

## Reproduction

From this directory, with the pinned attributed source in sibling `certified-hubbard-external-346726/` (or original scratch sibling `lts_hubbard_comp346726/`). Both replay scripts check the original source Git blob SHA before importing. The archive includes a copy of our prior upper checker as `upper_reference.py` and `pack_standalone.py` assembles single-file evidence. The standalone generated checker has no external dependencies other than NumPy. The archived scripts differ from the tested scratch scripts only in locating and checking the sibling source.

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python extension.py 300
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python extension.py 1000 --resume
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python extension.py 1200 --resume
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python independent_extension.py dual_ext_2500.npz
```

Or verify saved witness directly using only the final command. The standalone evidence file regenerates the dual in a single 2500-iteration run and checks it with exact verifier, avoiding binary assets. It includes our existing upper-bound witness and prints one JSON interval. No filesystem writes or network in standalone path.

## Scope

This is an original further lower certificate at the precise finite QMBL row `Hubbard/square_64_P_28_8` (source blob `d89ea4d6063f459e5d64b66eaa7623a83a7a942a`). The momentum witness depends on finite geometry, density, contractions and trace bounds. It does not automatically transfer to other lattice sizes, boundary twists, or population counts. The method can be rerun on regenerated finite constraints; none of these bounds should be labeled variational upper energies or official QMBL records.
