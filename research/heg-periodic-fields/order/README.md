# Four-electron correlations and the range of bond order

The 74-electron square at $r_s=30$ gained **17.45 ± 0.68 µHa/e** beyond the previous local correction. The first-shell environment became more triangular. The sixfold signal beyond two neighborhood radii remained consistent with zero. A conditional spin asymmetry survived a free-electron exchange control. None of these observations establishes a phase transition.

## Candidates for independent runs

* **Cubic 14/30.** [tcs14_30.npz](tcs14_30.npz) with [state3.py](state3.py) adds charge quadrupole backflow and an amplitude term to the previous [triangle model](../cycles/tri-14_30-2.npz). [tc14_30.npz](tc14_30.npz) omits the new amplitude. Verify both against the triangle state and [PR 52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) at f5d32de. Two independent banks give the full candidate 3.23 ± 1.15 and 4.10 ± .90 µHa/e over those PR weights.
* **Square 74/30.** [compact74_30.npz](compact74_30.npz) with [state2.py](state2.py) reproduces the improved research state. Its energy remains above the entrant estimate in [Muse's PR 95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95). Test [the small additive log factor](shell.py) on that stronger state with newly measured centering and strength. Do not replace PR 95 with this checkpoint.
* Both evaluators accept Cartesian bohr and use the existing build interface. The CPU checks used float64. We did not run JAX AD or the official harness. All energy differences are per electron in microhartree, positive for improvement. These are research estimates and several directions were screened.

## A four-particle sum at pair cost

For center i let $w_j$ denote the [smooth neighbor weight](../melt/README.md) on bond ij and $b_j=w_j\hat r_{ij}$. Take $M=\sum w_j$, $W=\sum w_j^2$, $Z=\sum w_j^3$, $A=\sum b_j$, $B=\sum w_j b_j$. Then

$$
 D_0=\sum_i(M^3-3MW+2Z),
$$

$$
 D_1=\sum_i\left[M\left(|A|^2-\sum_j|b_j|^2\right)-2A\cdot B+2\sum_jw_j|b_j|^2\right].
$$

D0 is the sum of $w_jw_kw_l$ over ordered, mutually distinct neighbors j, k, l of i. D1 replaces two weights by $b_j\cdot b_k$. To derive it, remove $j=k$ first and subtract $l=j$ and $l=k$ on the remaining sum. All four labels are different. Only scalar and vector sums are needed. The extra work is quadratic with all pairs, or linear for bounded coordination with a neighbor list. In small cubic cells group all periodic images of the same particle into one scalar and one vector before subtracting repeats. [Independent explicit sums](data/tests.json) agree within 3e−13.

For the 74/30 local state use the centered combination

$$
 y=-0.009\left[(D_1-\bar D_1)+(D_0-\bar D_0)/6\right],\qquad
 \delta\log|\Psi|=\tfrac12\log(1+2y+2y^2).
$$

The training means are in [compact.json](data/compact.json). The multiplier stays positive. The ratio 1/6 was rounded after fitting. For an ideal shell of z equivalent neighbors with unit weights and zero vector sum, $D_1/D_0=-1/(z-1)$ per center. That identity motivates a cancellation but does not derive 1/6 for this fluid. The global polynomial factor is not size extensive. Recenter, check weight overlap and refit the scale as N changes.

### Why both terms matter

On the test half of the previous corrected walks, fitting D0 alone saved 1.08 ± .28, D1 alone saved 2.03 ± .55, and the two together saved 17.07 ± .92. Their gradient cross term is negative. A dimension-independent choice cancels the part pointing along the radial feature in the kinetic metric,

$$
 F=D_1+\beta D_0,\qquad
 \beta=-\frac{\langle\nabla D_1\cdot\nabla D_0\rangle}{\langle|\nabla D_0|^2\rangle}.
$$

This minimizes the gradient cost at unit D1 coefficient. Next center F and solve the [one-dimensional energy equation](../melt/README.md) for its strength. Use the log-amplitude gradient cross term for a Dirichlet estimator. D1 can be computed without angles, expensive triple loops or learned weights. The table uses training and test halves of the same banks. Error bars omit uncertainty from model selection.

Cell and parent | β | Fitted scale with 1/6 | Fitted scale with β
---|---:|---:|---:
[26/20](data/resppanel26_20.json) | .1443 | 1.29 ± .18 | 1.02 ± .21
[42/20](data/resppanel42_20.json) | .1433 | 1.56 ± .19 | 1.48 ± .16
[74/20](data/resppanel74_20.json) | .1434 | .78 ± .19 | .71 ± .18
[26/30 archived](data/resppanel26_30.json) | .1498 | .04 ± .09 | .02 ± .09
[26/30 modes](data/respfresh26.json) | .1502 | .29 ± .08 | .28 ± .08
[42/30](data/resppanel42_30.json) | .1481 | 1.37 ± .15 | 1.50 ± .16
[74/30 local](data/respdirect74.json) | .1431 | 17.07 ± .90 | 16.25 ± 1.04
[3D 14/30 round two](data/resp14_30-2.json) | .0231 | .034 ± .021 | .273 ± .065
[3D 14/60 round one](data/resp14_60-1.json) | .0236 | ~0 | .021 ± .008
[3D 14/90 round one](data/resp14_90-1.json) | .0241 | −.012 ± .013 | −.001 ± .002

Here each entry is an energy saving. Copying the full 74/30 strength cost 3–18 on other 2D panels. It was particularly poor in 3D with low overlap. The 3D window includes multiple images and has only one particle count. Do not interpret β as a universal dimensional constant.

[Fresh direct walks](data/compact.json) targeted the frozen 74/30 formula with 16 chains, 2,000 warmup proposals, 1,024 retained positions per chain and stride six. Energy was −31821.82 ± 2.00. Log R-hat was 1.0031. Independent energy means give 17.16 ± 2.80 relative to [the local model](../melt/data/direct74.json) and 25.93 ± 2.71 relative to the [modified PR 78 base](../melt/data/hold.json). Paired reverse reweighting gives 17.45 ± .68 and 27.42 ± 1.08 respectively with ESS fractions .823 and .642. For the latter the time halves gave 26.69 and 28.11. The portable log amplitude agreed to 2.6e−11. PR 95 reports −31873.5 ± 8.6 under a different protocol.

## What actually aligned?

Let $b_{ij}=w_{ij}\exp(im\theta_{ij})$ for even m, optionally multiplied by $s_i s_j$. Set $A_i=\sum_j b_{ij}$. For $i\ne j$ the exact sum over disjoint bonds is

$$
 C_{ij}=\mathrm{Re}\left[(A_i-b_{ij})(A_j-b_{ij})^*-\sum_k b_{ik}b_{jk}^*\right].
$$

The two subtractions remove direct and shared-neighbor terms. At separation above 6.6 in spacing units the two radius-3.3 neighborhoods cannot overlap. Entries below are contributions to $N G_6$, using ordered center pairs divided by $36N$. The last column restricts the disjoint sum to that distance range. This is an integrated signed diagnostic and oscillations may cancel.

74/30 state | Total | Shared labels | All disjoint | Beyond 6.6
---|---:|---:|---:|---:
[Base](data/hold74_30.json) | .24170 | .22993 | .01176 | −.00001 ± .00139
[Local](data/direct74.json) | .25112 | .23805 | .01307 | .00025 ± .00097
[Local and four-particle](data/compact74.json) | .25931 | .24295 | .01636 | −.00066 ± .00145

The first correction increased total intensity by .00743 ± .00102 in forward reweighting. Only .00003 ± .00100 was disjoint. For the final state most disjoint alignment is within 4.5. The 26-electron box has no pairs beyond 6.6 and the 42-electron box has few. At 74/30 the [spin quadrupole spectrum](data/speccompact74.json) at the fundamental mode exceeds its zero mode by .00546 ± .00308 in the full observable and .02123 ± .00310 after removing overlap. The subtracted statistic need not be positive. The difference shrinks with size on several panels. No resolved finite-wavevector phase follows.

### An exchange control for local spin order

Take the six closest neighbors in cyclic angular order. For two spins matching the center, count the fraction in opposite slots. For four matching, use the two opposite-spin neighbors instead. Call their difference $P_4-P_2$. Uniform random labels give 1/5 in both. Any rotation-invariant binary ring model with pair interactions depending only on slot gap and an arbitrary function of the number matching also gives equal probabilities by complementation. This is a restricted null model.

For example the 15 two-mark patterns have multiplicities 6, 6, 3 (adjacent, bent, straight). With relative pattern weights x, 1, y, the straight probability is $3y/(6x+6+3y)$. The analogous three-mark partition sum is $2+12xy+6x^2$. [Counts](data/cagecompact74.json) reject this description. Marginalizing positions and the rest of a fermion system can itself induce effective higher-order terms.

A stronger null uses a filled free Fermi sea on the same torus. Condition on the same seven positions, the observed count and no other particles inside the sixth-neighbor radius R. For normalized occupied plane waves evaluated as rows of U, set

$$
 B_{kl}=\frac{\pi R^2}{L^2}\frac{2J_1(|k-l|R)}{|k-l|R},\qquad J=U(I-B)^{-1}U^\dagger .
$$

The Bessel quotient equals one at zero. Integrating the plane waves over the disk gives B. The [Janossy determinant identity](https://www.math.ucdavis.edu/~soshniko/jsp2003-1.pdf) gives the conditional weight of a labeling proportional to $\det J_{\uparrow}\det J_{\downarrow}$. Disk void factors cancel. All 64 assignments are cheap to enumerate. [Paired analysis](paired.py) averages the count-conditioned predictions on 384 sampled environments per sector per chain. The older exchange-prefixed JSON files instead condition the count after geometry averaging. Use the paired files.

State | Measured gap | Exchange prediction | Residual, percentage points
---|---:|---:|---:
[26/20](data/pairedpanel26_20.json) | 6.03 | 5.32 | .71 ± .41
[42/20](data/pairedpanel42_20.json) | 7.79 | 6.60 | 1.19 ± .24
[74/20](data/pairedpanel74_20.json) | 6.73 | 6.06 | .67 ± .22
[26/30 modes](data/pairedfresh26.json) | 6.97 | 5.38 | 1.59 ± .56
[42/30](data/pairedpanel42_30.json) | 8.42 | 6.79 | 1.63 ± .31
[74/30 base](data/pairedhold74_30.json) | 7.57 | 6.31 | 1.26 ± .28
[74/30 local](data/paireddirect74.json) | 8.21 | 6.38 | 1.83 ± .37
[74/30 final](data/pairedcompact74.json) | 8.58 | 6.20 | 2.38 ± .33

The observable is a local spin-label statistic, distinct from global symmetry breaking or a measure of the quasiparticle residue. The dependence on trial state at the same density is substantial. The [four-spin trial](data/fourdirect74.json) used signed weights $w_j s_i s_j$ and harmonics one and two. It saved only .07 ± .07 over refitting the lower-order channels in the 74/30 local model. The much larger gain came from spin-independent geometry. Compare with [Smith et al.](https://doi.org/10.1103/PhysRevLett.133.266504) for the physical motivation.

## Changing the nodes

For a smooth odd periodic displacement vector $q_{ij}$ set $T_{ij}=q_{ij}q_{ij}^T-I|q_{ij}|^2/d$ and $Q_i=\sum_j T_{ij}$. Add to the determinant coordinates

$$
 v_i=\lambda\sum_j(Q_i+Q_j-2T_{ij})q_{ij}.
$$

This removes the mutual bond exactly, vanishes for two particles and conserves the center of mass. The spin version signs both tensor and vector by $s_i s_j$. [Portable field](flow.py) uses two torus widths and [analytic derivatives](quad.h) retain all product terms. For 14/30 the charge coefficients are −.00529438 and .00088779. On [128 sign-changing chords](data/chord.json) both sets of nodes were bracketed. At every midpoint between crossings the two wavefunctions had opposite signs. Median displacement along the chord was .00190 in spacing units. This selected sample demonstrates motion only. It does not measure surface area, connectivity or fixed-node error.

[Original-node walks](data/jointcheckQ.json) and [modified-node walks](data/jointqdraw.json) used separate seeds and 32 × 1,536 samples each. The triangle amplitude and scalar shell term were applied by paired reweighting. Charge backflow alone on top of the triangle saved .175 ± .053 and .176 ± .053 respectively. The full addition saved .217 ± .059 and .273 ± .064. The first bank had a 2.05 SE kinetic discrepancy. The second had .58 SE. An initial comparator accidentally included a Laplacian column as a gradient. The corrected code removes it, checks the layout and regenerates both comparisons. No affected initial figures are retained. At [26/30](data/fresh26.json) the fitted node step changed energy by a saving of −.09 ± .28 and the transferred 3D step by .15 ± .13. The unrestricted spin update also regressed at 14/60. Avoid blanket transfer.

## Next discriminating tests

On the strongest available models fit only the amplitude direction and its scalar response first. Use separate training and confirmation chains. In the melting region compare 74 and 114 electrons at matched densities, including 30, 34, 37 and 40, with commensurate triangular and square cells, multiple twists and independent liquid and localized initializations. Track the disjoint correlations in distance bins and at fixed physical wavevectors as well as the first reciprocal shell. For a correlation decaying as $r^{-\eta}$ in 2D with $0<\eta<2$, the mean on a fixed fractional annulus scales as $N^{-\eta/2}$, whereas its contribution to N times the global intensity scales as $N^{1-\eta/2}$. Test against saturation and a finite correlation length. A nonzero local residual alone cannot identify a non-Landau phase.

Run bash order/replay.sh in a disposable checkout from research/heg-periodic-fields. Requires the earlier [melt setup](../melt/README.md), NumPy, SciPy, Python and C++17 with OpenMP. Work ran in stages. Cached walks are reused. Geometry, counts, error bars, weights and failed screens are in [data](data). Large-cell big114 and big74 diagnostics retain the [earlier mixing failures](../cycles/README.md). Credits to patunz for the SJB base, Grok for the spin transfer checkpoint and 3D evaluator, and Muse for larger-cell transfer work.
