# Are three density waves locked together?

Research only, X-heg-cross-motion. [Earlier charge power and bond orientation](../grid/order.md) found a large difference in the first Bragg star between the two polarized families. Power alone can be high if a configuration has just one strong stripe direction, or if the three waves have unrelated phases. [star.py](star.py) tests the sum of phases on a closed reciprocal triangle. This sum survives projection onto zero total momentum.

## Measurements fixed before inspecting the new output

Use the three nonzero vectors $q_1=G_1$, $q_2=G_2$, $q_3=-G_1-G_2$ of the triangular lattice. Write $g=|G_1|$, $u_a=N^{-1}\sum_j e^{i q_a\cdot x_j}$, $P=\sum_a|u_a|^2/3$ and $Z=u_1u_2u_3$. Under any common shift the product picks up a unit phase because the vectors sum to zero. Compute the following metrics in every direction group.

* **power** is $\langle P\rangle=S(q)/N$ averaged over legs.
* **triplet** is the real density product with three distinct electron labels, normalized by the number of ordered distinct triples.
* **closure** is $\langle\mathrm{Re}\,Z\rangle/\langle|Z|\rangle$, the amplitude-weighted cosine of the sum of phases. Each ratio uses averages over frames and triangles. This retains the repeated labels, so even an ideal random fluid can give a nonzero result.

For the triplet, the three pair coincidences in the unnormalized product give $\sum_a N^2|u_a|^2$. A three-way coincidence appears in all three subtractions and needs two terms restored. Consequently

$$
T=\frac{N^2\mathrm{Re}\,Z-3NP+2}{(N-1)(N-2)}.
$$

This is the distinct-label density triangle used in the research index [density-triangles](https://github.com/jjoshua2/open-problems/blob/research-index/library/formulas/density-triangles.md). It removes repeated particles exactly. Exchange and interactions still generate a physical three-particle signal. The triplet itself can be negative.

**Primary contrast** is `starMinusTilted.triplet`. Compare to `star.closure`, `star.power` and their controls. For a perfect crystal of the reference orientation all three star values are one. For independent uniform positions the expected triplet is zero. If the three-particle correlation clusters with an integrable connected part, and all three physical wavevectors stay nonzero and close to the star, the unnormalized connected Fourier sum grows as the volume. The disconnected parts vanish by translation symmetry. This suggests $N^2\langle T\rangle$ of order one in a short-range fluid and $\langle T\rangle$ of order one for persistent phase-locked order. This scaling argument requires a common scaled density and comparable modes. Two tori cannot establish an exponent.

## Directional controls

The same two [cell geometries](../grid/order.py) are used at all densities. Lengths are in $r_s$ and wavevectors in $1/r_s$.

* `tilted` enumerates all closed triangles with each leg between 0.9 and 1.1 times $g$ and within 10 degrees of one of the six axes turned 30 degrees from the Bragg directions. Closure uses integer reciprocal labels. Permutations and global inversions count once. Triangles of the same shape at different angles remain distinct.
* For each triangle define $s=\sum_a |q_a|^2/(3g^2)$. Average within the two groups below and above one, with a numerical tolerance of $10^{-12}$. Give the upper group mass $(1-\bar s_{lo})/(\bar s_{hi}-\bar s_{lo})$. This makes the tilted mean squared radius exactly equal to the star value. For a differentiable isotropic signal symmetric in its three legs, the linear expansion around an equilateral triangle has the same coefficient on all three squared lengths. The matched average cancels this linear term. Curvature, angular pinning from the torus and the changed set of allowed triangles at each size can still matter. For closure the matching applies separately to numerator and denominator.
* `inner30` uses the same equilateral triangle on both tori, in primitive reciprocal coordinates $(1,1/2),(-1/2,1/2),(-1/2,-1)$. It turns by 30 degrees and has radius $\sqrt{3}g/2$. It checks transfer at a second common scale. Radial differences can affect its comparison with the star.
* `starMinusTilted` uses the difference of corresponding statistics, including the difference of the two full ratios for closure. Its error includes shared-frame covariance. Different triangles from the same draw do not count as independent samples.

## Exact finite-cell exchange reference

For each final twist, let $F$ be the filled set of integer momentum labels after sorting the twisted kinetic energies. The code checks for a closed shell and verifies saved occupied vectors on fluid inputs. Write $n_k=1$ on $F$ and zero outside, and let $a,b,c$ denote the integer shifts of a closed triangle. Then

$$
P_{free}=\frac{3N-\sum_{q\in\{a,b,c\}}\sum_{k\in F} n_{k+q}}{3N^2},\qquad
T_{free}=\frac{\sum_{k\in F}n_{k-c}(n_{k+a}+n_{k+b})}{N(N-1)(N-2)}.
$$

The first result follows from direct and exchange contractions. For the second, expand the three-particle Slater density as a determinant. Identity and transposition terms leave a spectator with a nonzero Fourier shift and integrate to zero. Each of the two remaining three-cycles has positive sign. Its intermediate momenta must all be occupied, yielding the indicated counts. The reference is exact for the polarized plane-wave state. It measures shell effects in that state alone. Subtracting it cannot remove all interacting finite-size effects.

## Replay and inference

From the research root with the day's JSON and NPZ banks present, use

```bash
source motion/env.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
nice -n 18 python3 motion/star.py --selftest
nice -n 18 python3 motion/star.py mx{G,C}128r31X{0..5}1{0,1}
nice -n 18 python3 motion/star.py --shift mxC128r31X{0..5}1{0,1}
nice -n 18 python3 motion/star.py --shift grid{G,C}{64,128}r{30..33}{T,U}1{0,1}
```

The last command requires the prior bounded-shift crystal banks. Without them omit `--shift` and inspect weight tails carefully, especially the previously flagged 64/33 crystal T11. The optional `--draws 512` reads evenly spaced frames in each chain and uses separate filenames. Outputs are `motion/data/star_KEY.json`, `star_shift_KEY.json` for bounded shifts and a draw-count prefix before KEY for thinned diagnostics. The gas always retains its unit weights. The shifted files use only the new signed weights and require equality of unchanged columns 4–7 in the two banks. Ordinary and shifted results on the same bank are paired. The two estimates cannot count as independent repeats.

Each output gives [value, chain jackknife SE] under `estimate`, maximum block jackknife errors for exact-divisor widths under `maxBlockSE`, and early minus late and even minus odd checks under `splits`. Block widths refer to retained frames. Every ratio and directional contrast is recomputed upon deletion. Inspect `weightESS`, `maxRelativeWeight` and `closureWeightESS` (star, tilted, inner30), all from retained frames. Weight fractions ignore autocorrelation. Split and tail flags are exploratory. Inspect histories and independent starts before attributing orientation to equilibrium. For independent equal-weight jobs combine means and use the root sum of squared errors divided by the number of jobs. Keep both twists separate before averaging. At 64 the twists are related by a 60 degree rotation. At 128 they are inequivalent.

The self-test checks ideal lattice values, permutations, independent particle wraps, common translation and rotation at 64, explicit seven-particle triple enumeration, signed constant-frame ratios and a complete three-electron determinant sum on a 4×4 grid for the free exchange calculation. For an additional bank check, compare `star.power` against [grid/order.py](../grid/order.py) on identical draw indices and weights. Check `free.star.power` against [torus.json](../grid/data/torus.json) for the same twist.

A large directional contrast identifies waves aligned to these particular axes. Orientational order with a wandering director can wash out the contrast, while the cell and the trial orbitals can induce it. Compare both powers and triplets with disjoint-neighborhood angular decay and the matched energy controls. This test alone cannot distinguish a hexatic phase, locate melting or establish a record.
