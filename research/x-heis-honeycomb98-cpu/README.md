# X-heis-honeycomb98-cpu (2026-12-26)

Target: `Heisenberg/honeycomb-7x7_98_P` (J2 = 0, 98 sites, periodic). Energies per site, S.S units. Own sampling, not a verifier score.

## Bars

- QMBL listed variational: -0.54596707 (VMC).
- Merged upstream entry, LatticeViT with Marshall sign, PR #59: -0.5460126295575988(8.8e-7). This is the real bar.
- Open upstream PRs on this row: none (checked 2026-12-26 21:10 ET).
- Earlier CPU attempt `X-heisenberg-honeycomb98-vmc` (branch hubbard-x-heisenberg-honeycomb98-vmc-20261225): dressed Jastrow-pair -0.5427(10), Marshall RBM about -0.5450, both above the bar.

## Local energy

The C++ pair sampler's host local energy (probe column 2) of the bare determinant equals the v1.14.3 connected-element local energy of the Marshall-signed state, (-1)^{sum of up-site indices}, to 6.1e-13 on 64 configurations sampled from the host. Nearest-neighbour bonds agree with the verifier (147 bonds); the 294 next-nearest bonds are present with coupling 0.

The dressed two-step energy of the pair x spin-Jastrow code (`pj3.py`, `pjrun.py`) matches the C++ second-order energy, including the stabilising switch (k = 1e-9) and the fade of s, to 2e-12 when the Jastrow is zero.

## Results, direct sampling

Marshall-signed projected pair state, inversion-symmetric singlet (74 parameters), started from the honeycomb Fermi sea with staggered field 0.3, or warm-started from the J2 = 0.2 state of X-j1j2-honeycomb98-cpu, trained by stochastic reconfiguration.

| state | seed | chains x samples | E/site | Hill (k = sqrt n, abs. deviation) |
|---|---|---|---|---|
| pair + 2 Lanczos steps | 11 | 32 x 300 | -0.543247(104) | 3.26 |
| pair + 2 Lanczos steps | 22 | 32 x 300 | -0.543205(159) | 3.18 |
| pair x spin Jastrow + 2 steps, t 0.696, s 0.0807 | 11 | 16 x 16 | -0.543299(590) | 2.17 |
| pair x spin Jastrow + 2 steps, t 0.696, s 0.0807 | 22 | 16 x 16 | -0.544749(862) | 2.41 |
| same, t 0.70, s 0.050 | 33 | 16 x 16 | -0.541351(1187) | |
| same, t 0.70, s 0.050 | 44 | 16 x 16 | -0.539781(1351) | |

Pair hosts: -0.5297 to -0.5303. Two-step coefficients from the 3 x 3 solve on samples of the two-step state: t 0.614, s 0.0688 (tsp from the staggered sea).

Spin Jastrow (99 translation classes) on the trained pair state: host about -0.538 to -0.539. The host-sample reweighted two-step estimate was -0.547, but held-out and direct samples show that estimate is optimistic.

Pool of the pair two-step seeds: -0.543234(87), 32 SE above LatticeViT.
Jastrow two-step seeds, unweighted mean: -0.54402; inverse-variance pool -0.54376(49), 4.6 SE above LatticeViT.

No state is below the listed value or the merged LatticeViT entry. Not packaged. No verifier score. No upstream pull request.

## Next step

A third Lanczos step, or a Jastrow trained together with the two-step factor, would be needed. The direct Jastrow sampler costs about 0.3 s per dressed local energy and about 5 minutes per 16 x 16 run, so it is usable, but the energies above do not justify packaging.
