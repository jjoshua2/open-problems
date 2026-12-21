# Alternating backflow, pairing, and amplitude updates

Research estimates in µHa per electron. Positive savings mean lower energy. These are new CPU samples. No official leaderboard score is implied. All systems here use spin balance, Gamma twist and a square or cubic cell.

## What to verify

Prioritize [tri-14_30-2.npz](tri-14_30-2.npz) with [grok.py](grok.py) for independent direct sampling against PR 52. Use [14_30-2.npz](14_30-2.npz) with the modes evaluator as the ablation. The other files include unsuccessful experiments retained for diagnosis.

Cell | Eight sweeps over one, first round | First round over starting file | Next round over preceding round
---|---:|---:|---:
[14/30](data/14_30-1.json) | 1.29 ± 0.56 | 1.17 ± 0.92 | [2.25 ± 0.44](data/14_30-2.json)
[14/60](data/14_60-1.json) | 0.87 ± 0.27 | 1.65 ± 0.28 | —
[14/90](data/14_90-1.json) | 0.44 ± 0.11 | 0.64 ± 0.22 | [−7.58 ± 0.54](data/14_90-2.json)
[26/30](data/26_30-1.json) | 1.10 ± 0.48 | 1.14 ± 0.72 | —

At 14/30 the first round had a 2.73 SE group contrast. Round two saved 4.60 ± 1.07 vs PR 52 with a 2.05 SE kinetic discrepancy. A [long repeat](data/repeat14_30.json) found only 1.92 ± 0.99. [Round three](data/14_30-3.json) saved −0.61 ± 0.40 vs round two and 0.26 ± 0.99 vs the start with a 2.73 SE kinetic discrepancy. These noisy comparisons on different banks need not add up. Do not extrapolate the initial 4.60 estimate.

Screen each new step on unused chains before rebuilding. The [14/30 second step](data/line14_30.json) looked favorable and the [third](data/line14_30-3.json) did not. At [14/90](data/line14_90.json) the screen predicted a loss of 7.38 ± 0.63 for the full second step and even one eighth had no clear gain. These are retrospective checks. At 26/30 log R-hat was 1.0112 and a [long repeat](data/repeat26_30.json) gave −0.73 ± 0.46 with log R-hat 1.0087. Keep the 2D donor.

Against the newer pinned PRs, first rounds saved [−0.06 ± 0.37 at 14/60](data/compare14_60-1.json) and [−0.35 ± 0.26 at 14/90](data/compare14_90-1.json). Adding Grok's amplitude changes to our new states gave 0.18 ± 0.36 and −0.01 ± 0.26 relative to those same PRs. Neither warrants a replacement.

## A shared optimizer for 2D and 3D

Let the displacement and pairing update be u (including orbital-dependent terms) and the positive-amplitude update be a. Use the local energy model

$$
 Q=2f^T u+2b^T a+u^T N u+2u^T C a+a^T H a.
$$

For a real signed state write O for the centered nodal parameter logarithmic derivatives, T for the corresponding local energy derivatives, F for the centered positive-factor derivatives and e for the centered local energy. At fixed u, the energy of an additional positive factor exp(d) equals the average of the current local energy plus the squared-gradient cost of d, reweighted by exp(2d). Differentiating its first derivative with respect to u gives the mixed block

$$
 C=\left\langle(T+2eO)F^T\right\rangle.
$$

The first term describes the change in local energy. The second describes the change in sampling probability. Dropping the latter would miss part of the coupling. This assumes smooth parameter variation and the same antisymmetric sector. Singularities near zeros can still cause heavy-tailed estimates.

[Implementation](iterate.py) uses f = mean(e O), b = mean(e F), the symmetrized signed tangent energy matrix for N, and the kinetic Gram matrix plus positive part of the weight curvature for H. It omits the second derivative of the amplitude limiter. N uses a scaled diagonal shift of at least 0.01. H uses 0.0005 diagonal regularization. These matrices approximate the local energy surface.

With P and R denoting the regularized inverses of N and H, each sweep is

$$
 u_{j+1}=-P(f+C a_j),\qquad a_{j+1}=-R(b+C^T u_{j+1}).
$$

The largest eigenvalue of the feedback matrix R Cᵀ P C controls convergence in this approximation. The raw estimates were 0.980, 0.966 and 1.009 at 14/30, 14/60 and 14/90, and 0.970 at 26/30. We rescaled C to cap this eigenvalue at 0.85. This keeps the quadratic iteration stable. It cannot guarantee lower energy in the nonlinear wavefunction. The limiting update can also be obtained by solving

$$
 (N-C R C^T)u=-f+C R b,\qquad a=-R(b+C^Tu).
$$

This is a 23-dimensional solve after eliminating the amplitude. Eight sweeps reuse one set of Monte Carlo derivatives. A new round samples the changed wavefunction and rebuilds all the matrices. The actual finite-step wavefunctions are evaluated before taking any savings seriously.

## Experimental design

Starting files are [cycle-14_30](../modes/cycle-14_30.npz), [all-14_60](../modes/all-14_60.npz), [all-14_90](../modes/all-14_90.npz), and [all-26_30](../modes/all-26_30.npz). The first equals the PR 52 checkpoint byte for byte. PRs 50 and 65 have changed beyond these donors. The 26/30 donor is our own later research model.

The initial bank has 24 chains × 640 positions for each system. Fit on 12 chains and check on the other 12. The first sweep, second, fourth and eighth were all scored. The [direct tests](test.py) use 32 fresh uniform starts × 1,280 positions at stride 14 after 2,000 warmup proposals. Later fits use every second position in the first 16 chains. The [line checks](search.py) use every fourth position in the remaining 16 chains. Repeats use 40 × 2,560, computing local energy on alternating positions. Errors are chain-based, with paired delete-chain ratios for comparisons. Weight ESS measures overlap only. An energy difference between paired states is not a fixed-node error. The parent uniform compression stress is unresolved. Compression flags here concern only equilibrium panels.

## What transfers

[Triangle experiment](triangle.py) groups triples of reciprocal vectors summing to zero by their squared lengths, restricted to squared length at most four. It fits the real part of the product of either three charge densities or one charge and two spin densities. Embedding square vectors in the plane z = 0 permits the same grouping in both dimensions. The gradient uses all three differentiated factors. Each fit adjusts only the new triangle amplitudes and their centering constant inside the limiter. These are split-sample estimates with gradients checked by finite differences.

Cell | Three charge | Charge and two spin | Both
---|---:|---:|---:
[14/30](data/triangle14_30.json) | 0.35 ± 0.12 | 0.46 ± 0.24 | 0.79 ± 0.29
[14/60](data/triangle14_60.json) | 0.52 ± 0.11 | 0.91 ± 0.22 | 1.26 ± 0.23
[14/90](data/triangle14_90.json) | 0.28 ± 0.06 | 0.16 ± 0.06 | 0.41 ± 0.09
[26/30](data/triangle26_30.json) | 0.03 ± 0.05 | −0.15 ± 0.09 | −0.12 ± 0.08

Refitting both triangle families after the alternating updates saved [0.71 ± 0.31 at 14/30](data/triangle14_30-2.json), [0.47 ± 0.18 at 14/60](data/triangle14_60-1.json) and [0.31 ± 0.07 at 14/90](data/triangle14_90-1.json) vs the updated states. The latter two are not comparisons against the newer PRs.

[Fresh confirmation](data/tri_check.json) used 48 new chains × 2,048 positions drawn from round two at 14/30. That state saved 1.98 ± 0.66 over PR 52. The frozen triangle correction saved another 0.855 ± 0.106. The joint paired saving was **2.83 ± 0.67 over PR 52**, using the covariance of both differences. Weight ESS fractions were 0.995 for the triangle state and 0.984 for PR 52. The portable triangle log amplitude agreed to 3.2e−13 on the first configuration of each chain. This is reweighting with the exact positive-factor kinetic correction. The extra term leaves the nodes unchanged. Direct walks targeting the triangle state and official verification remain outstanding.

## Larger systems

Let h = k²γ be the displacement in phase units per unit sine sum on the first shell, k = 2π/L. The previous rule uses h = 0.01. It keeps an individual contribution fixed, while the total depends on the density fluctuation. A local alternative estimates the best increment with two equal and opposite trial shifts δ,

$$
 \Delta h=\frac{\delta}{2}\frac{E(-\delta)-E(+\delta)}{E(-\delta)+E(+\delta)-2E(0)}.
$$

This requires positive curvature resolved above sampling noise and an optimum within the sampled interval. [Phase probes](phase.py) with δ = 0.005 gave imprecise increments at all four smaller fitted states. Do not treat the formula as a measured universal exponent.

The [large-cell runs](big.py) use the archived order-2 [square weights](../return/weights.json), no pairing, 16 chains × 448 and alternating uniform and compressed starts. Direct sampling used h = 0.01, with paired changes scored on the same walks. Both cells missed the 1.01 log-amplitude R-hat target, so these are screening diagnostics only.

* [74/20](data/large74_20.json) saved 0.84 ± 0.34 over zero. Moving from .01 to .015 saved only 0.05 ± 0.16. The log R-hat was 1.019, the chain grouping contrast was −2.55 SE and kinetic disagreement was 2.10 SE.
* [114/10](data/large114_10.json) lost 0.75 ± 0.86 against zero. Reducing .01 to .01 × 74/114 saved 0.93 ± 0.27 relative to .01. Increasing to .015 cost 1.69 ± 0.44. The log R-hat was 1.0185 and kinetic disagreement was 2.05 SE. The scaled result does not establish an improvement over zero.

## Reproduction and credits

From research/heg-periodic-fields run bash cycles/replay.sh to build the CPU code, adding --full to regenerate the experiments in a disposable checkout. The full sequence was run in stages. Results can vary with compiler and floating point behavior. Requires Python, NumPy, SciPy, C++17 and OpenMP. Use float64 Cartesian bohr in the portable evaluators. Unprefixed weights use [modes/state.py](../modes/state.py). Files starting with tri- or combined- use [grok.py](grok.py), the Apache-2.0 evaluator from [Grok's CSS revision](https://github.com/jjoshua2/open-problems/blob/bf9afddf8ae4546f84b9b05306a7fc789b2e86bd/qmbl-heg3d-beyond-modes/state.py). Original SJB credit to patunz and larger-cell work to Muse. The pinned PR 50 and 65 checkpoints are from bf9afdd and d3c82a7 respectively. [Comparator](compare_new.py) uses analytic higher-shell backflow derivatives and exact positive-factor gradient costs. Both model log values were checked against portable wavefunctions. The 65 comparison uses the newer evaluator with the optional spin bispectrum absent.
