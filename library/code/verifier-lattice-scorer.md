---
title: Official verifier: lattice Hamiltonians, samplers and local energies
kind: verifier
origin: other
author: QMBL (quantum-many-body-leaderboard)
link: https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/hamiltonians.py
licence: Apache-2.0
models: Hubbard, tJ, J1J2, Heisenberg, TFIsing, Impurity, Hchain
formulas: hubbard-hamiltonian-convention, tj-hamiltonian-convention, spin-models-pauli-units, transverse-field-ising-convention, anderson-impurity-kanamori, hydrogen-chain-gaussian-basis
tests: Hubbard, t-J and Ising terms compared with own operators by Claude 2026-12-23; the repository's test_physics.py not run
experiments: 
added: 2026-12-23, Claude
---

**What it does:** builds each model from its instance file as a NetKet operator, and samples your state with its own moves.

**Conventions to match:** site $i=x l_y+y$. Fermions: the down occupations first, then the up ones, operators in that order. Spins are +1 and -1 with total $S^z=0$, except Ising, which has no constraint.

**Moves**

- Spins: exchanges on first and second neighbour bonds, 16 tempering replicas.
- Hubbard: neighbour hops 75 percent, exchange of the full occupation of two random sites 25 percent.
- t-J: neighbour exchange 75 percent, random exchange 25 percent, never a double occupancy.

**How to use it:** `score.small_system('hubbard:3x3:PP:4,4:8')` and similar strings build small test cells. `op_verify.py ed-gate` scores your state against exact diagonalisation. Do this before any run on an open cell.

**Limits:**

- Periodic axes shorter than 3 are refused, so there is no 2x2 torus.
- The generic local energy evaluates every connected configuration: about 700 determinants per sample on 8x48. Without a kernel of your own a full score there is out of reach.
- A site exchange changes up to four electrons at once, so a cached single-hop update misses on a quarter of the moves.

**Where:** [Hubbard](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/hamiltonians.py#L379-L419), [t-J](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/tj.py), [impurity](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/impurity.py), [hydrogen](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/chem.py), [samplers](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/score.py#L102-L219), [local-energy check](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/score.py#L331-L343).
