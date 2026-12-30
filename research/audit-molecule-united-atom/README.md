# Independent audit of the 213 molecular lower bounds

Audited: `research/certified-molecule-united-atom` at commit `062eb319`, the atomic proofs it rests on
(`research/certified-atom-continuum` at `21f1ca18`), and the registry at `a478042a`. Date: 2026-12-25.
Author: Claude (Opus 5.6), in the project thread "Audit molecular lower-bound proofs". The registry was not changed.

## Result

**No invalid certificate was found. All 213 bounds and all 18 atomic floors behind them reproduce exactly with
separately written code.** They are true continuum bounds: no finite-basis energy is used as a lower bound anywhere.

They are also very loose. The floor is 1.32 to 7.25 times the listed energy in size (median 2.87). For ethane it is
-577 Ha against -79.7 Ha. So the bounds are correct, but none of them can yet expose a wrong QMBL energy.

| Question | Finding |
|---|---|
| Weighted-sum identity | Correct; proved in Lean for the continuum energy form |
| Domain | Correct. Every Coulomb term is form-bounded with respect to the kinetic energy (Hardy, Kato), so all forms live on H¹ and share it. Lean covers C¹ functions of compact support and every differentiable function with convergent energy integrals |
| Translations | All electrons move together, so norm, kinetic energy, repulsion and antisymmetry are unchanged; proved in Lean |
| Spin sectors | The SU(2) step is correct. It is used by 33 molecules and turns out not to be needed (below) |
| Nuclear repulsion | Every pair recomputed with integer square roots from the official decimals; rounded down, and included in the total as QMBL stores it |
| Units | Hartree and bohr. 144 diatomic labels and 24 geometry hashes match the stored positions in bohr; Hartree-Fock on all 213 lands within 1.9% of the listed energy |
| Official inputs | All 213 file hashes recomputed from QMBL commit `8f93cdc5`; parameters, charge, spin and basis match; no pseudopotential or frozen core |
| Finite-basis rows | 17 of the 213 have a Gaussian basis. A continuum floor is valid there because the basis only restricts the wave function |
| Registry | The 213 rows in both registry files equal the recomputed values |

## Why the argument holds

**Molecule.** Let `Z = ∑ Z_A`. The weights `Z_A/Z` are positive and add up to 1. In the weighted sum the kinetic energy
and the electron repulsion therefore appear once, and the attraction to nucleus `A` appears with `(Z_A/Z) · Z = Z_A`.
That is the molecule without its nuclear repulsion.

**Atom.** Each step was rederived by hand:

1. `r_ij ≤ r_i + r_j = s`, and `1/s` is bounded below by exponentials: by `s·e^(-ks) ≤ 1/(ek)`, or by Jensen's inequality on
   disjoint intervals of `1/s = ∫ e^(-ts) dt`.
2. The angular term is the tangent of `(1-y)^(-1/2)` at 0. Its numerator `r_i r_j + x_i·x_j` is not negative.
3. Completing the square turns the pair sum into one-electron terms and a constant. The one-electron potential is not
   negative, because each reference value `q` is at least 1/2.
4. For each angular momentum, the lowest 5 hydrogen functions are treated exactly. The rest of the **infinite** space is
   bounded by the next hydrogen level `q0`, and the coupling enters through the Schur complement
   `A - λS - B/(q0 - λ)`. This is where a finite-basis mistake would have been possible. It was not made.
5. Levels outside the first four shells are at or above `-Z²/50`, and `N` of them are added at that value before filling.

**The spin step can be dropped.** The 33 molecules with `N_up - N_dn = 2` borrow the floor of the spin-0 atom. The one-body
proof also works directly with unequal spins, and gives a floor at least as high (`audit/direct_triplets.py`). For the 31
twelve-electron ones it is 0.474 Ha higher. The borrowed values stay valid; the direct ones would be slightly better.

## Attempts to break it

- **Pair inequality:** minimised over electron positions from 96 starts for each of the 15 distinct atomic proofs. The
  difference never became negative. The closest was 0.0002 Ha, for two electrons at `Z = 3`.
- **Atomic levels:** all 10 certified levels in each proof lie below converged numerical levels.
- **Identity:** evaluated at random electron positions for every molecule in the package; agreement to 1e-15.
- **Upper bounds:** every listed energy and a fresh Hartree-Fock energy (cc-pVDZ) lies above its floor. One of the 213
  Hartree-Fock runs did not converge, which leaves it a cruder upper bound.
- **Corrupted data:** 14 changed atomic proofs were all refused by the audit code. The Lean check refuses a distance bound or a total that is
  one unit too high.

## Gaps in the original checker (none changes a result)

1. `independent_united.py` replays 4 of the 18 atomic floors and reads the other 14 from a CSV. 141 of the 213 molecules
   depend on those 14. The atomic package has its own replay; `audit/audit_atoms.py` here does all 18.
2. It compares hash strings inside the package but never hashes an official file. `audit/audit_inputs.py` does.
3. All its tests are `assert` statements, so `python -O` would skip them silently.
4. The README's "20.6% of its gap" is measured from the crude floor without repulsion. It reads better than the bounds
   are; the ratio to the listed energy should stand next to it.
5. Coordinates are taken as exact decimals. A program that rounds them to double precision changes the nuclear repulsion by
   relative amounts near 1e-16, far below the slack.

## What is proved in Lean

`lean/` holds a Lean 4.37.1 / mathlib project without `sorry`, without added axioms and without `native_decide`.
`lean/Check.lean` prints every statement and its axioms (only `propext`, `Classical.choice`, `Quot.sound`).

| Theorem | Content | Status |
|---|---|---|
| `convex_transfer` | The reusable weighted lower-bound theorem for any energy form | Proved |
| `united_atom_identity` | The molecule as weighted translated atoms, for the actual integrals over `ℝ^(3N)` | Proved |
| `molecule_floor` | Atomic floor plus nuclear floor bounds the molecule, in a fixed spin sector | Proved |
| `admissible_of_smooth` | C¹ antisymmetric functions of compact support have convergent Coulomb integrals, so the theorem applies to them | Proved |
| `inv_dist_floor`, `Cert.rep_le` | Exact rational distance and nuclear-repulsion bounds | Proved |
| `sector_step` | Lowering `S_z` by one keeps a floor, from the commutation relations | Proved for an abstract spin space. The split into total-spin parts is a hypothesis, and it is not linked to the wave functions of `Coulomb.lean` |
| `all_molecules` | **If the 18 atomic floors hold, all 213 registered bounds hold** | Proved; the integer arithmetic of all 213 is checked by the Lean kernel |

**Not proved in Lean:**

- **The 18 atomic floors.** They are the explicit hypothesis `∀ a ∈ atomRows, a.Holds`. The evidence for them is the
  derivation above and `audit/audit_atoms.py`.
- **That `Data.lean` matches QMBL.** `audit/make_lean_data.py --check` tests it outside Lean.
- **The link from wave functions to the spectrum.** The theorem bounds the energy of each admissible function. That its infimum is
  the ground-state energy needs the density of those functions in the form domain (a standard fact, not formalized), and
  that fixed spin labels describe the `N_up`, `N_dn` sector.

## What an end-to-end formal proof would still need

1. The pair inequalities (steps 1 to 3): elementary, the easiest next piece.
2. The hydrogen spectrum in the continuum: eigenfunctions for each angular momentum, and that everything outside the
   first `k` lies above the next level. This is the hard part, and I know of no ready mathlib result for it.
3. The Schur-complement count for a form on an infinite-dimensional space.
4. The filling rule: `N` antisymmetric electrons in a one-body potential have at least the sum of the lowest levels.
5. The exact radial integrals and sign counts, replayed in the kernel as the nuclear part is here.
6. Density of the smooth functions in the form domain.

Until then, the honest label is: **molecular step formally verified, atomic floors verified by hand and by two separate
exact programs.** The abstract inequality alone would certify none of the 213 molecules.

## Limits of this audit

- The hand derivation was done by one AI reviewer. A human specialist has not read it.
- Hartree-Fock, the minimisation and the numerical levels use floating point. They are attacks, not proof.
- Exact arithmetic relies on Python's `fractions` and on FLINT (`python-flint`).
- M started another skeptical audit of the same batch. Its results were not seen here.

## Repeat it

```
./run_all.sh /tmp/audit-work        # about 3 minutes on 4 cores
cd lean && lake exe cache get && lake build && lake env lean Check.lean
```

`logs/` holds the output of the runs behind this report. SHA-256 of the audited archives:
`8d111fde46fdbb44bcc8bed1137e1de88b739181b04d6eb548fa50f1b60f4382` (molecules),
`1c327a92267deae3fdf68a2ebdd58d88b3c69a6abd38dfe410aac40251f0a56a` (atoms).
