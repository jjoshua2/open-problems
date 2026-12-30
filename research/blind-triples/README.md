# Predicting three-electron motion from pairs

**December 30, 2026 UTC · Research only.** The fixed correction helped in 10 of 11 additional Hubbard cases. In the electron gas, accounting for occupied intermediate orbitals turned a failed test into six prospective improvements. There are **zero new verified records**. The gas comparisons use a finite set of plane-wave determinants. They do not evaluate the submitted real-space wavefunctions.

[Hubbard table](hubbard.csv) · [Gas table](comparison.csv) · [Listed values and open PRs](targets.csv) · [Hubbard fix in PR 21](https://github.com/jjoshua2/open-problems/commit/d13e9096dfdd692b7c1b40b0913f5d74ec5f19f2) · [Experiment logs](https://github.com/jjoshua2/open-problems/tree/research-index/log)

## What was blind

The original Hubbard test clustered pairs by amplitudes from an exact solution. The new prediction uses the Hamiltonian, lattice symmetries and exchange of the two spins. The 4×4 test has 215 opposite-spin excitations in 28 geometric classes. The trial energy and its sign-reversed control were saved before calculating new reference energies. Three previously reported couplings on the 4×4 cell are controls. Eleven cell and coupling combinations were additional tests. The six Jastrow updates and the pair optimization use the Hamiltonian. The strength of the triples correction is always one.

For the gases, the listed values and pending submissions were visible when selecting targets. We fixed the intervention before running it. The first 17 results informed the change in how occupied intermediates are treated. Reusing them checks the explanation. We reserved three additional densities, then another three benchmark cases after the first three succeeded. These are separate prospective batches. They test the prediction on new inputs, with no fitted triples strength. They are a small high-density sample.

## Hubbard results

Percentages give the fraction of the gap to the lowest numerical reference found in the Fermi sea symmetry sector that the correction closes. The parent is a Jastrow factor times a state with variational pair amplitudes. A positive value means lower energy. The gap calculation uses the reference only for scoring.

| Cell, electrons per spin | U/t = 2 | 3 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|
| 4×4, 5 | 71.87% | 67.15% | 60.97% | 46.02% | 29.22% |
| 3×3, 5 | 79.63% | | 46.66% | | −51.01% |
| 4×3, 3 | 28.02% | | 21.57% | | 8.84% |
| 5×3, 3 | 61.61% | | 58.34% | | 48.66% |

The 3×3 strong-coupling case went from 0.864674 to 0.892866 t in total, a loss of 0.00313247 t/site. Reversing the sign also lost. The weaker Jastrow-only parent improved in all 14 cases. The reverse sign raised the energy for every lattice parent. None of these are large QMBL Hubbard instances.

[Predictions](predictions.json) use full configuration sums with symmetry reduction in binary64. [Lanczos references](references.json) use up to 100 steps from the Fermi sea. The final two recorded energies differed by at most 3.2e−13 t. This checks stability within that sector. A lower state in another sector is possible.

## Gas results

We optimized the sea and double excitations by a residual iteration with a two-vector Rayleigh–Ritz step. The trial adds a finite list of triple excitations, with no further optimization. The kinetic energy, exchange, neutralizing background and Coulomb matrix elements use the continuum Hamiltonian on this support. The numbers are variational estimates at fixed cutoffs. There is no statistical sampling error in these sums. Truncation, floating point and implementation errors remain.

1. The [leading expression](gas-results.json) applies the interaction to doubles, keeps its triples component and divides by the negative free excitation energy. It helped on 16/17. At 2D N=18, rₛ=2 it raised the energy by 210.49 µHa/e.
2. The [first screened implementation](screened-results.json) extended pair amplitudes into blocked orbitals with a transfer average. Adding the connected momentum term to that product raised the energy in all 17 cases. At 2D N=50 the first gap included just 64 triples and missed the 0.1 µHa/e gate. At 3D N=54 it included zero triples and stopped. Both failures and the larger-gap diagnostics are retained.
3. The [revised implementation](holes-results.json) treats an occupied intermediate as a hole. The connected term improved the matching product and the doubles state on 12/12 unique 2D and 13/13 unique 3D cases. This includes six prospective cases, 17 reused cases and two recovery comparisons. The reversed sign always lost to the matching product. Against the simpler leading expression the revised state won 17, tied 7 within 0.1 µHa/e and lost one, 2D N=26 at rₛ=0.1 by 0.558 µHa/e. Seven repeats with a larger cutoff on 3D N=14 are excluded from all unique counts.

### Prospective gas comparisons

Energy saved in µHa per electron, computed as control minus revised energy. The product column isolates the connected term. The leading column compares complete alternatives.

| Batch | Cell | rₛ | vs doubles | vs product | vs leading |
|---|---|---:|---:|---:|---:|
| fresh | 2D N=10 | 0.62 | 1579.727 | 169.480 | 99.109 |
| fresh | 3D N=14 | 0.23 | 78.633 | 4.485 | 0.087 |
| fresh | 3D N=38 | 0.32 | 21.851 | 1.844 | 0.017 |
| extension | 2D N=58 | 1 | 11.481 | 0.335 | 165.132 |
| extension | 3D N=66 | 1 | 81.883 | 6.777 | 88.605 |
| extension | 3D N=54 | 0.5 | 55.770 | 12.552 | 2.317 |

On 2D N=18 at rₛ=2 the revised state saved 62.17 µHa/e over doubles, a swing of 272.66 µHa/e relative to the leading expression. Only 2.66 µHa/e of that improvement over doubles came from adding the connected term to the revised product. The changed product accounts for much of the effect.

### Record comparison

[Targets](targets.csv) use the listed variational values in the [index snapshot](https://github.com/jjoshua2/open-problems/blob/2c89666363bd30461dc0039c4792c5494e059146/data/progress.csv) and its three [additional targets](https://github.com/jjoshua2/open-problems/blob/a50e6b55a332f838e7aafaaa5e399feb34f27368/data/progress.csv). The corresponding [QMBL data](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/main/data) and [pending submissions](https://github.com/quantum-many-body-leaderboard/open-problems/pulls) are separate comparisons. The threshold is a reduction of more than three quoted standard errors plus 1e−7 Ha/e. This is a screen against the quoted uncertainty. It does not account for systematic error or prove a record.

| State | Clears listed value | Clears pending submission |
|---|---:|---:|
| Doubles | 13/18 | 0/18 |
| Leading triples | 14/18 | 0/18 |
| Revised product | 14/18 | 0/18 |
| Revised product plus connected term | 14/18 | 0/18 |

Doubles already had a lower point estimate in 14 cases. The one threshold crossing was 3D N=14 at rₛ=0.7, from 1.92 to 5.07 quoted errors. The leading approximation and revised product both passed there too. The revised energy of 1.51436124 Ha/e trails [#600](https://github.com/quantum-many-body-leaderboard/open-problems/pull/600) at 1.51275113 Ha/e. With the larger cutoff, two N=14 point estimates edged below pending numbers by less than 0.12 quoted errors. Neither qualified. The four listed misses are 2D N=58 and 3D N=38, 54 and 66. No entry was created or replaced.

## How the occupied paths work

For a central particle a, let G and H be transfers from the other two particles. Write d for their dot product in kinetic-energy units, Vg and Vh for interactions, and D for the three-particle gap including the screening shifts. The direct pair amplitudes Tg and Th come from the opposite-spin doubles of the parent. A prime means the complementary pair from the occupied intermediate. Add the following product and numerator divided by D, then antisymmetrize over final assignments and sum over choices of the central particle.

| Intermediate a+G, a+H | Product u | Numerator |
|---|---:|---:|
| both unoccupied | Tg Th | −d u |
| both occupied | −Tg′ Th′ | d u |
| occupied, unoccupied | 0 | d (Vg/Vh) Th Th′ |
| unoccupied, occupied | 0 | d (Vh/Vg) Tg Tg′ |

An orbital outside the cutoff contributes no path. Keep any surviving path directly. With bare pairs −V/D₂ and no screening, the sum must agree component by component with the triples generated by the Hamiltonian. The maximum error was 1.05e−17 or less. This identity tests signs and exchange. It does not prove the screened extension is optimal or establish priority. See [gas.js](gas.js) for the scaled units and dispersion in each dimension.

## Reproduce

The recorded computations ran in V8 binary64. Use a modern Node.js runtime with CommonJS and no dependencies in this directory. Run the trial command and preserve its output before the reference command. The code prints JSON and reads no run-specific checkpoint. For the full rerun compare energies with the archived JSON to 1e−9. Runtime and final rounding can vary.

```sh
node hubbard.js > trial-replay.json
node reference.js > reference-replay.json
node gas.js > gas-replay.json
node screened.js > screened-replay.json
node holes.js > holes-replay.json
node regression.js
node audit.js
```

[Regression](regression.js) compares spatial and spin grouping with direct small-cell sums in both dimensions, checks the bare identity, replays 4×3 and independently counts 4×4 symmetry classes. [Audit](audit.js) checks the archived files and derived CSVs. The V8 checks passed. The shell environment did not start. The Python regression in PR 21, Python triage and a standard QMBL verifier pair were not run. [Times](times.json) are elapsed milliseconds by batch, with overlapping work possible. There is no reliable CPU billing or hardware information.

**Provenance.** [Hubbard source](https://github.com/jjoshua2/open-problems/commit/1d3f33100c1bdba8586eac9831eeb42eea0d7929) · [frozen Hubbard predictions and leading gas source](https://github.com/jjoshua2/open-problems/commit/3fc4f585c80a5e330a2870c5ae908db4815f8623) · [first scores and screened source](https://github.com/jjoshua2/open-problems/commit/c3f5fe89aa94296bfdfa29826a9653b35e684fe1) · [screened failures and revised source](https://github.com/jjoshua2/open-problems/commit/02fde5e1fd882345dbf1e69113dfe182f19e946b) · [initial revised scores and extension inputs](https://github.com/jjoshua2/open-problems/commit/023067d44fe5af716cb09b9887f3397017a29ea0). The final replay wrapper passes only the density to the transfer-average routine so that the array index cannot select a different path.

**Next discriminating test.** Keep the best trained pair state fixed, compare no triples, leading triples, revised product and full correction on identical support, then check any winning candidate independently. The present study leaves open whether the gains survive on the much stronger trained states or at low density.
