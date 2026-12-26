# Knowing the energy versus knowing the state on small Ising squares

A 4×4 open square at h=1 can have **50% ground-state probability** and still come within **0.000002425 per site** of the exact energy. Take an equal superposition of the two lowest eigenstates. At h=2 the same per-site accuracy guarantees ground-state probability above **99.989%**. The gap increases by a factor of 4,974.59. This is a concrete reason to record symmetry and the gap alongside variational energy.

We enclose both lowest **total** Pauli energies by integer inequalities, and tighten five existing TFIS-FIN calibration floors. These are solved calibration instances. No new leaderboard entry or infinite-size extrapolation is involved.

| Open square | h | Ground total, approximate | First gap, approximate | Sufficient excess per site for 99% ground probability |
|---|---:|---:|---:|---:|
| 3×3 | 0.5 | −12.449185353068 | 0.000043806940494 | 4.8674e−8 |
| 4×4 | 1 | −26.860504639528 | 0.000077578442377 | 4.8486e−8 |
| 4×4 | 2 | −35.907257620409 | 0.385921223047 | 2.4120e−4 |
| 4×4 | 3 | −50.186623882778 | 2.381459915066 | 1.4884e−3 |
| 4×4 | 3.5 | −57.824369776404 | 3.440353209724 | 2.1502e−3 |

For a normalized state of expected total energy at most U, ground weight is at least 1 − (U − E₀,lo)/Δ_lo by spectral decomposition. The last column rounds 0.01 Δ_lo / N down. Monte Carlo means need a justified upper error allowance before using this inequality. An exactly even trial cannot contain the odd partner. The same bound remains valid but may be very conservative. [Bounds on the next even level](EVEN.md) give a stronger guarantee and reverse the h = 1 to 2 gap comparison for exactly even states.

## Why the odd minimum gives the full gap

Use the [Pauli convention](../../library/formulas/transverse-field-ising-convention.md) H = −Σ ZZ − hΣ X on nearest neighbors, h>0. In the Z basis the finite-volume ground state ψ is unique, strictly positive and even under global reversal, by irreducibility and positivity of exp(−tH). A parity calculation by itself would not exclude a lower even excitation. The following argument uses ferromagnetic couplings.

For any increasing function f of the classical ± spins, with the coordinatewise order, the ratio

$$
\frac{[e^{-tH}(f\cdot e^{-TH}\mathbf{1})]\,(x)}
{[e^{-(t+T)H}\mathbf{1}]\,(x)}
$$

is increasing in the initial spin configuration x. To see this, Trotterize the two intervals with the same product factors in numerator and denominator. The ratio is the expectation of f on the intermediate slice of a classical slab with initial slice fixed and free final boundary. A step δ gives nonnegative spatial couplings δ and positive time coupling log(coth(δh))/2 from the two entries cosh(δh), sinh(δh). Couple single-site heat-bath updates for ordered boundary configurations using identical sites and uniform draws, starting with all free spins minus. Each conditional plus probability increases with its neighbors. Order is preserved and the two finite strictly positive heat baths converge. This proves monotonicity for the slabs, hence in their finite-matrix Trotter limit.

Taking T to infinity gives the increasing-function-preserving ground transform

$$
P_t f = e^{t E_0}\psi^{-1}e^{-tH}(\psi f).
$$

In the space weighted by ψ², centered increasing functions span the mean-zero subspace. Indeed principal up-set indicators form a triangular basis in any linear extension of the spin order, and centering removes the constant. At least one centered increasing f therefore has nonzero projection on the first excited eigenspace. As t tends to infinity, exp(tΔ) P_t f tends to that projection, still increasing and nonconstant. Its values at the two extreme configurations differ. Its odd part is nonzero and is an eigenfunction at the same gap by reversal symmetry. This proves the identification, including in case of degeneracy.

## Positive witnesses and independent replay

Rotate each spin by a Hadamard. Then H = −Σ XX − hΣ Z, with reversal eigenvalue (−1)ʷ for w set bits. A = hN I − H has diagonal 2h(N−w) and one unit transition for each edge bit pair. Each parity sector is connected since flips along a path toggle only its endpoints. For a strictly positive v, the minimum and maximum of (Av)ᵢ/vᵢ enclose the top eigenvalue by averaging with the positive Perron vector. Subtract in reverse order from hN. These are deterministic bounds even when v was rounded during iteration.

- [Primary](parity.js) groups configurations by the eight square symmetries, retaining every bond multiplicity. Integer power steps propose witnesses. Only the final unrounded ratios enter the certificate.
- [Independent audit](audit.js) constructs different vectors by in-place relaxation and residual steps. It then expands to every configuration, reconstructs neighbors by site-index differences, checks positivity and multiplies out both inequalities on every row. This step does not rely on a symmetry reduction. It also checks the previous exact fractions, the gap subtraction and the interval widths.
- [Source identities](sources.csv) match the [pinned QMBL geometries](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/TFIsing) and the live blobs checked on 26 December 2026. The 3×3 source reports −1.38324 per site. It is consistent at its printed precision. Prior floors come from [TFIS-FIN](https://github.com/jjoshua2/open-problems/tree/6764a7015d850066a5efb7e215ef5a5ba8bbd3c7/research/certified-tfising-finite).

Run with Node.js 18+ in this directory.

```sh
node parity.js > replay.csv
diff -u intervals.csv replay.csv
node audit.js
```

[Exact CSV](intervals.csv) uses integer multiples of 10⁻¹⁸, except for L and h. All 262,656 rows passed the independent implementation, 512 on the 3×3 and 65,536 on each of the four 4×4 problems. The two programs were replayed in V8. This is an arithmetic and derivation check by Codex agents, without human peer review.
