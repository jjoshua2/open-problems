# Triangular Heisenberg CPU (X-heis-triangular-cpu), checkpoint 2026-12-27 00:50 ET

Energies are per site in S.S units (QMBL totals are Pauli; per-site S.S = E / 4N).
All numbers below are our own exact diagonalization or our own direct sampling, not verifier runs.
No row is beaten yet. Nothing packaged, no verifier run.

## Rows and listed values (QMBL data, S.S per site)

| row | listed | method |
|---|---:|---|
| Heisenberg/triangular_100_O | -0.5147668 | DMRG |
| Heisenberg/triangular_144_O | -0.5150648 | DMRG |
| Heisenberg/triangular_196_O | -0.5137806 | 2D RNN |
| Heisenberg/triangular_256_O | -0.5166797 | 2D RNN |
| periodic rows | -0.55143 to -0.55315 | ViT / GCNN / ResNet |

Earlier scout on branch hubbard-x-tri-heis-cpu-20261226 (1f79b20f1): Dirac + local-energy factor stayed above listed values (196_O about -0.507, 144_P about -0.537).

## Checks

- Bonds and site order from research-stable 2.6 verifier (`triangular_cluster`). Open L x L rhombi; 108, 300, 768, 1200, 1728 periodic are 3 m^2 C6v clusters.
- The pair library `libpair.so` (copied from the earlier scout) uses psi = (-1)^(sum of up-site indices) det f[up, down]. Its local energy (column 2 of `probe`) matches the exact Hamiltonian on 4x4 open.
- In `run`, column 0 is the base local energy. In `probe`, column 2 is the base local energy.

## Exact small clusters (S.S per site)

| cluster | exact | Dirac + Marshall | one Lanczos step | two Lanczos steps |
|---|---:|---:|---:|---:|
| 3x4 open | -0.472722 | -0.465595 | -0.471877 | -0.472485 |
| 4x4 open | -0.481853 | -0.471862 | -0.480004 | -0.481161 |
| 4x4 periodic | -0.534720 | -0.521607 | -0.528610 | -0.530562 |
| 3x4 periodic | -0.577568 | -0.505398 | -0.530088 | -0.540275 |

One Lanczos step is the polynomial factor psi (1 + c1 E_L). Two exact Lanczos steps use (H^2 psi), which the stored W gives as W + E_L^2 only away from zeros of psi. Near zeros of psi the stored neighbour W loses all digits, so a two-step estimate from the tables is not reliable without a stable rewrite.
A distance-shell spin Jastrow on the Dirac state improves 4x4 open only to -0.47520, and 3x4 open to -0.46734. Simple projected BCS variants did not beat the Dirac state on 4x4 open.

## Open rows, projected U(1) Dirac state (direct sampling, 16 chains)

| row | Dirac | listed |
|---|---:|---:|
| triangular_100_O | -0.49307(48) | -0.51477 |
| triangular_144_O | -0.49537(103) | -0.51506 |
| triangular_196_O | -0.49710(71) | -0.51378 |
| triangular_256_O | -0.50060(61) | -0.51668 |

One Lanczos step on triangular_100_O, from sampled moments of E_L and (H^2 psi)/psi over 320 base samples: -0.49963, coefficient c1 = 0.0237. Still about 0.015 per site above the listed value.
Edge chemical potentials and sublattice fields on the Dirac hopping changed 100_O by less than 0.002.

## Memory notes

Stochastic reconfiguration of an unrestricted pair function (N^2 parameters) on 100 sites peaked at about 2.0-2.5 GB RSS, above the 0.8 GB limit, and was stopped. A symmetry-tied fit ran within memory but the imposed inversion/reflection tying does not preserve the Dirac pair function, and the energy fell to about -0.42.

## Next step

Stable evaluation of two exact Lanczos steps, then a pair-function optimization that keeps memory under 0.8 GB (parameter classes that respect the Dirac signs, or minibatch derivatives).

## Two-step scan on triangular_100_O

Neighbour entries whose stored W has |W| > 1e4 (about 0.3% of neighbour entries) were replaced by the one-step factor, because W loses its digits near zeros of psi. With that clipping, the best point on 320 base samples is c1 = 0.25, c2 = 0.005: -0.50483 +- 0.00092 per site. The clipping biases the estimate (checked on 4x4 open, where it shifts the energy by about 0.001), so this is only a scout. It remains about 0.010 above the listed -0.51477.

## Later checkpoint, 2026-12-27 00:55 ET

Unrestricted pair-function optimization by minSR (sample-space stochastic reconfiguration, so the N^2 x N^2 matrix is never formed) on triangular_100_O, starting from the Dirac pair function. Peak RSS about 0.47 GB.

Measured after the first 60 steps, direct sampling, 16 chains, 960 samples per seed:

| seed | E/site | SE |
|---|---:|---:|
| 11 | -0.500590 | 0.000430 |
| 23 | -0.501125 | 0.000728 |

The continuation stayed near -0.501 to -0.502 through step 127.

On the seed-11 samples of that optimized state (960 samples):
- one Lanczos step from sampled moments: -0.508217, c1 = 0.0220
- clipped two-step scan (neighbour |W| > 1e4 replaced by the one-step factor): best -0.508427 +- 0.000732 at c1 = 0.25, c2 = 0.005

Both remain above the listed -0.51477. Hill indices were not computed.

Next-nearest hopping t2 added to the Dirac hopping on 100_O made the energy worse for every t2 tried (t2 = 0: -0.4947(14); |t2| = 0.1 to 0.4: -0.4928 to -0.4557).

The same minSR fit on triangular_196_O peaked at about 1.21 GB RSS and was stopped after 7 steps (about -0.499). A subspace test on small clusters was stopped because it reached about 1.7 GB RSS.

No row beaten. Nothing packaged. No verifier run.
