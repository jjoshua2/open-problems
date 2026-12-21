# Local bond correlations, density triangles and finite-size order

These tests measure variational states. The 2D data support short-range sixfold correlations in the sampled square cells. There is no phase boundary or thermodynamic energy estimate here. Energy savings are in µHa/e, positive for improvement, with one chain-based SE. [Raw results](data) include unfavorable trials. No leaderboard PR changed.

## A finite-size prediction

Use positions in units of $r_s$, $a^2=2\pi/\sqrt{3}$, $u=r^2/a^2$ and $t=\mathrm{clip}(3.3-r,0,1)$. The radial window $w=u^3e^{3-3u}t^3(10-15t+6t^2)$ is smooth at both ends. It emphasizes the first neighbor shell. Define

$$
 A_{i,m}=\sum_{j\ne i}w_{ij}e^{im\theta_{ij}},\quad
 \Psi_6=\frac{1}{6N}\sum_i A_{i,6},\quad
 G_6=\langle|\Psi_6|^2\rangle .
$$

The local column averages $|A_{i,6}/6|^2$. The constant six normalization keeps local coordination changes visible. The ring averages $S(q)=\langle|\rho_q|^2\rangle/N$ within 0.50 of the first ideal triangular reciprocal radius. Peak is the largest ensemble mean in that ring, with selection bias. Intensities are dimensionless.

Cell | Local | Global G6 | N G6 | Ring | Peak
---|---:|---:|---:|---:|---:
[26/20](data/bonds26_20.json) | .11046 | .009292 ± .000060 | .2416 | 1.186 | 1.235
[42/20](data/bonds42_20.json) | .10951 | .005678 ± .000040 | .2385 | 1.167 | 1.218
[74/20](data/bonds74_20.json) | .10961 | .003230 ± .000025 | .2390 | 1.169 | 1.236
[26/30](data/bonds26_30.json) | .11889 | .010705 ± .000069 | .2783 | 1.275 | 1.370
[42/30](data/bonds42_30.json) | .11636 | .006307 ± .000045 | .2649 | 1.233 | 1.314
[74/30](data/bonds74_30.json) | .11171 | .003321 ± .000054 | .2458 | 1.182 | 1.232

At 20 the first two cells suggested $G_6\simeq 0.24/N$. The prediction .00324 was stated before reading 74/20, when sampling was already underway. At 30 the amplitude decreases with size. Do not fit a phase exponent from three different finite trial models. Even at 20 there is a large automatic contribution from sharing a bond. With $R=\sum_{i<j} w_{ij}e^{6i\theta_{ij}}$, the disjoint-edge numerator is exactly

$$
 |R|^2-\sum_i|A_{i,6}|^2+\sum_{i<j}w_{ij}^2.
$$

Dividing by $9N^2$, its mean at 20 is .000506, .000314, .000179. Multiplying those by N gives .0132, .0132, .0133. Disjoint edges can still be nearby. A more stringent next test is the connected correlation as a function of separation in several cell geometries. The 26/30 quadrature imbalance $\langle\mathrm{Re}\,\Psi_6^2\rangle=-.000315\pm.000071$ flags anisotropy compatible with the square box. [Noisy triangular point sets](data/controls.json) strained into the same squares with independent coordinate noise of SD 0.18 produced G6 of .205, .397, .300 respectively. These check sensor sensitivity, not crystal energies.

For spin replace the phase by $s_i s_j e^{2i\theta_{ij}}$. Under uniformly permuting balanced labels, the mean product of two bond signs is 1 for equal edges, $-1/(N-1)$ for adjacent edges and $3/[(N-1)(N-3)]$ for disjoint edges. We subtract this conditional expectation from the spin intensity and divide by N. [Exact enumeration](controls.py) checks the formula for eight labels. All six excesses are negative. This control also removes the physical association of spin with positions, including exchange effects. It cannot exclude spin nematicity. The short-range spin correlations discussed by [Smith et al.](https://doi.org/10.1103/PhysRevLett.133.266504) motivate measuring spin and charge separately.

## What reduced the energy

At 74/30 define three local features as the particle averages of the squared magnitudes of $A_{i,2}$, its spin version, and $A_{i,6}$ without the factor 1/36. Center on the training means and form $y$ with coefficients (−1.05852, +.36255, +.01561). Multiply the real wavefunction by

$$
 B(y)=\sqrt{1+2y+2y^2}.
$$

The factor is strictly positive and preserves all nodes. The [portable function](correction.py) takes dimensionless coordinates. Extract indices 0, 2, 4 of both local weights and means from [frozen.json](data/frozen.json). [Independent checks](data/portable.json) use NumPy and finite differences. The JAX branch was not exercised in this environment.

[Initial test](data/bonds74_30.json) gave 7.33 ± 1.11 from local terms. On [16 fresh chains × 1,024 positions](data/hold.json) the frozen local result was 9.03 ± .58 with weight ESS fraction .831. Uniform and compressed starts gave 8.65 and 9.41. Time halves gave 9.53 and 8.51. Charge quadrupole alone gave 7.21 ± .34. Removing the shared radial diagonal $2\sum_{i<j} w_{ij}^2/N$ from every local feature and refitting gave 8.62 ± .55. Fitting radial and angular terms independently gave 9.11 ± .55, beating radial alone by 7.56 ± .53. Adding the global channels to the three local features cost .30 ± .14. The angular signal is mostly local.

[Direct corrected-state sampling](data/direct74.json) with 16 × 1,152 configurations after 2,200 warmup proposals at stride six gave −31804.66 ± 1.96. The independent energy difference was 8.77 ± 2.68. Reverse reweighting on these walks gave 9.78 ± .52 with ESS fraction .837 and log R-hat 1.0053. Local correction gradients in the CPU sampler agreed with the independent analytic code within 1.4e−15. [Sixfold intensity](data/order.json) increased from .003266 ± .000032 to .003393 ± .000034, a difference of .000127 ± .000046. This exploratory shift in one size includes shared-bond terms and is insufficient to infer a phase.

The baseline at 74/30 uses [Grok's PR 78 parameters](https://github.com/jjoshua2/open-problems/tree/77dc3fa234270556a3f0dc7e85ad70d52961ec36/qmbl-heg2d-74b-transfer-spin3) inside our 1.5 amplitude limiter. This is a modified trial state. Its fresh base estimate was −31795.88 ± 1.83. [Muse's PR 95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) reports −31873.5 ± 8.6 for a different model and protocol. The correction has not been tested on PR 95. No record claim.

## A scalar transfer equation

For a centered proposed amplitude direction F let $e$ be centered local energy, $K=5\cdot10^5/(Nr_s^2)$ in these units, and define

$$
 s=\langle F^2\rangle,\quad b=\langle eF\rangle,\quad
 d=\langle eF^2+K|\nabla F|^2\rangle.
$$

Integration by parts for a real periodic state gives the energy shift for a multiplier $1+tF$ as $(2bt+dt^2)/(1+st^2)$. For $s>0$ and resolved positive curvature the minimizing root is

$$
 t_*=\frac{-2b}{d+\sqrt{d^2+4sb^2}} .
$$

If the sampled estimator is the base local energy plus $K|\nabla U|^2$ for an existing log correction U, add $K\langle\nabla U\cdot\nabla F\rangle$ to b and $2K\langle F\nabla U\cdot\nabla F\rangle$ to d. The matrix version is a generalized eigenproblem on the constant plus all features. We evaluate the proposed update with the positive B above on held-out samples. The root is exact for the linear multiplier only. No universal density exponent or exact many-body solution follows. Reject poorly conditioned fits and check overlap and actual energy.

[Tied bond direction](tied.py) uses $N(-F_{2,c}+F_{2,s}/3)/74$. A unit step gained 9.51 ± .61 on part of the 74/30 repeat but lost 5 to 17 on every other panel. Fitting a single scalar on the first half gave 1.006 at 74/30 and magnitudes below .07 elsewhere. This is retrospective and reuses the same samples. Most donors already model angular correlations. Reusing the direction with a measured response is safer than assuming a size law.

## From three densities to three electrons

For a closed triangle $q_1+q_2+q_3=0$ define C and S as charge and signed spin density. Restricting the particle sum to three different labels gives the exact identities

$$
 T_{CCC}^{\ne}=C_1C_2C_3-\sum_i|C_i|^2+2N,
$$

$$
 T_{CSS}^{\ne}=C_1S_2S_3-|C_1|^2-|S_2|^2-|S_3|^2+2N .
$$

The second follows because two spin labels on the same electron multiply to one. [Brute-force enumeration](data/controls.json) agreed within 8e−14 in 2D and 3D. Shell averages here use squared lengths up to four where each shell is one point-group orbit. Larger shells may require splitting orbits.

The [projected fits](distinct.py) compare raw triangles with independent pair shells plus distinct triangles. The latter improved on pair shells alone by .89 ± .34, .51 ± .12 and .30 ± .06 at 14/30, 60 and 90. They did not decisively beat raw triangles. At 26/30 the joint fit lost 5.12 ± 4.25 and the underlying walk missed the log mixing target. Keep that failure visible.

[Scalar transfer](transfer.py) of the raw triangle direction between cubic densities gives these gains relative to the target round. Scale is fitted on 16 chains, scored on the remaining 16. Directions and density choices were explored on this family, so these are split-sample diagnostics. Rows share target samples.

Source → target | Scale | Gain
---|---:|---:
[60 → 30](data/transfer14_30-2.json) | .243 | .34 ± .16
[90 → 30](data/transfer14_30-2.json) | .245 | .46 ± .15
[30 → 60](data/transfer14_60-1.json) | .604 | .17 ± .05
[90 → 60](data/transfer14_60-1.json) | .699 | .49 ± .11
[30 → 90](data/transfer14_90-1.json) | .824 | .02 ± .05
[60 → 90](data/transfer14_90-1.json) | .835 | .27 ± .06

## Coupled nodal update

[Direct Schur solve](solve.py) uses the same derivative matrices and coupling cap as [eight sweeps](../cycles/README.md). On the existing 32-chain first-round walks [paired comparisons](checkstep.py) against eight sweeps saved .416 ± .203, .098 ± .087, .054 ± .025 and .089 ± .043 for 14/30, 14/60, 14/90 and 26/30. The last sign reversed between the training-bank screen and validation, with the same 2D mixing caveat. This tests finite steps, not runtime speedup. Derivative estimation dominates. Retain independent line checks and never assume the quadratic optimum is safe.

## Reproduction and scope

Run bash melt/replay.sh from research/heg-periodic-fields in a disposable checkout with the [cycles dependencies](../cycles/README.md). Scripts ran in stages. The script regenerates earlier banks when absent. The capped SJB panels use [archived weights](../return/weights.json) variant all at 26 and 42, joint at 74/20, and the separately pinned PR 78 checkpoint at 74/30. Base SJB credit to patunz, transfer and angular work to Muse and Grok. All are spin balanced, zero twist and square. The first five use 16 chains × 1,536 after 2,200 proposals at stride six. The initial 74/30 panel uses 12 × 768 after 1,600 at stride five. Starts alternate uniform and compressed. Log rank/folded R-hat ranged from 1.0011 to 1.0069. Some energy splits or start contrasts exceeded two SE, including 26/30 and 42/30. Diagnostics are in the JSON files where the generic energy field for an observable denotes mean and SE. Chain jackknife errors omit model bias, selection, finite-size error and residual mixing.

No paired fluid vs crystal comparison, quasiparticle residue, twist averaging, fixed-node extrapolation or official verifier was performed. A phase search requires comparably optimized liquid, localized and symmetry-flexible states, matched cells and twists, and independent size scaling of order and energy differences. An invertible smooth backflow alone maps a nodal set homeomorphically. A change in connectivity needs a more general antisymmetric component or a loss of invertibility.
