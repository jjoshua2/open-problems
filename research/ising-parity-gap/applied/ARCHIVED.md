# Ten archived Ising trials checked against their even-sector gaps

The archived [TFIS-FIN proofs](../../certified-tfising-finite/UNPACK_AND_REPLAY.md) contain two integer trial vectors per calibration problem, labeled coarse and final. We expanded all 525,312 amplitudes across the ten vectors and reproduced every recorded rational Rayleigh quotient exactly. Each vector is invariant under global spin reversal. The ground-state probability is greater than **1 − 1.387 × 10⁻²²** in all ten cases.

At 4×4, h = 1, using only the full gap and energy bounds the final trial's missing ground weight by 6.00 × 10⁻¹⁵. Applying a variance bound with that same tiny gap actually gives a *weaker* guarantee. With the [even gap](../EVEN.md) the variance bound improves on the energy guarantee by more than 43 million times. That factor compares upper bounds on the same state's error. The state itself has not changed.

| Side | h | Final miss cap from energy | Final miss cap from variance and even parity | Tighter energy bracket | Total bracket width at most |
|---|---:|---:|---:|---|---:|
| 3 | 0.5 | 2.139e−14 | 1.630e−25 | Tie | 5.947e−25 |
| 4 | 1 | 5.997e−15 | 1.387e−22 | Final | 3.638e−22 |
| 4 | 2 | 2.478e−18 | 1.305e−22 | Final | 1.728e−22 |
| 4 | 3 | 3.395e−19 | 6.863e−25 | Coarse | 3.598e−24 |
| 4 | 3.5 | 3.837e−20 | 2.146e−25 | Coarse | 1.571e−24 |

The [exact best endpoints](best.csv) give total and per-site fractions. The displayed caps and widths round upward. For each problem, the named version has both the smaller Rayleigh energy and the larger Temple lower bound, or ties. The two older wins are tiny. The exact total energy differences are below 10⁻²⁷, and the archive version labels alone do not establish a cause. Keep both versions for calibration. These trial vectors were built for a proof. The result does not evaluate a leaderboard checkpoint, a rounded ED comparison, or a sampled verifier mean.

## Exact checks

Let μ be the normalized trial energy, v its energy variance, ℓ the prior [ground floor](../intervals.csv), g a lower bound on the relevant excitation gap, and d = ℓ + g − μ > 0. All energies use total Pauli units.

* The energy-only missing weight is at most (μ − ℓ)/g. The table uses the unrestricted g for this comparator.
* For any a ≥ 0, the spectral expectation of (H − μ + a)² is v + a². Every excited component in the trial's sector contributes at least (d + a)² times its probability. Taking a = v/d proves the cap v/(v + d²). The [exact rows](archived.csv) retain both gap choices.
* On the even spectrum the polynomial (H − E₀)(H − ℓ − g) is nonnegative when g is the even gap floor. Its expectation gives the Temple inequality E₀ ≥ μ − v/d. Together with E₀ ≤ μ this tightens both prior endpoints on all five cells.

Run from this directory with Python 3.10 or later. [The script](archived.py) verifies the frozen archive SHA-256 and reads the ten witness vectors and original energy tables directly from the split archive. It uses no external packages. First reproduce the [full-gap check](../README.md) and [even-sector check](../EVEN.md), then run

```sh
python archived.py > replay.csv
diff -u archived.csv replay.csv
python archived.py --best > best_replay.csv
diff -u best.csv best_replay.csv
```

The 3×3 source was a corner clip of a 4×4 patch. Only the identity and transpose preserve that corner within the original D4 group. Its 144 archived amplitudes include the complement symmetry. The full 4×4 files use all eight geometric operations and complement. The code evaluates every bitstring with physical open bonds and one flip per site, using integers for 2H. Only archive IDs, layouts, coefficients and independently matched Rayleigh quotients are used from the old proof. No eigenvectors are recomputed.

[Independent audit](AUDIT_ARCHIVE.md) reconstructs absolute excitation thresholds and checks every fraction. Run `python3 audit_archive.py` from this directory.
