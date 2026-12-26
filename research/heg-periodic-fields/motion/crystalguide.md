# Gradient guide for the projected Cross crystal

**Research only.** This is an independent kinetic diagnostic and energy estimate for the frozen, fully polarized guide31CCross trial at \(N=128,\ r_s=31\). It uses the same physical target as the [ordinary comparison](plan.md). Do not add these measurements to a preassigned primary sample after seeing its result.

## Commands and files

From research/heg-periodic-fields with the original day native build available,

~~~bash
source motion/env.sh
research_cpu motion/crystalguide.py --test
research_cpu motion/crystalguide.py --rep 90 --tw 0 --count 128 --burn 64
research_cpu motion/crystalguide.py --rep 0 --count 8192
research_cpu motion/crystalguide.py --rep 0 1 --count 8192
~~~

The short run is a timing and numerical diagnostic. The last command reuses complete repetition 0 if present and adds independent repetition 1. The default is both twists. Use --tw 0 for final 10 or --tw 1 for final 11. The seed is \(46200000+100\,\mathrm{rep}+10\,\mathrm{tw}\), with independent shift and audit streams at offsets 1 and 2. Reserve these three seeds per job. Use a fresh repetition for a changed configuration or a retry after failure.

The settings are 12 independent chains, 1920 discarded trajectories, six leapfrog steps and nominal step .092 with independent uniform jitter of ±16% per chain and trajectory. The [sampler](../grid/umbrella.py) checks reversal and uses the full target ratio for both a tapered-force Hamiltonian proposal and a symmetric Gaussian proposal. Even chains start at sites with Cartesian Gaussian jitter of width .34, odd chains .115. Redraw only initial points with undefined signs or maximum absolute score components at least 13. No energy screen is used. The phase and primitive shift cell are unchanged.

Each job writes motion/data/cgCross0t10.json or its analogue and a replay bank under work/motion with coordinates, rows and column labels. The latter is **not** a day-format pinned bank. A completed job is reused only with the same configuration. Results for both twists are pooled with equal weights into motion/data/crystalGuide0.json or crystalGuide0_1.json. Single-twist summaries have a twist suffix. Keep individual results and warning flags. The default size uses about 210 MiB per twist on disk. Allow roughly 10–16 minutes per twist on four CPU threads as a planning estimate from X0 timing. Inspect recorded draw, projection, total seconds and peak KiB.

## Anchor mixture

All coordinates are in \(r_s\) bohr. Let \(\psi\) be the real signed pinned state, \(g=\nabla\log|\psi|\), \(q=|g|^2\), \(c=3N\), \(F=1+q/c\) and \(G=\psi^2 F\). Draw pinned coordinates \(X\) from \(G/\int G\). The derivative of every common Fourier term contributes to the score. This remains true when the common Fourier **value** cancels from a translated amplitude ratio.

Follow [the bounded shift law](../grid/bounded.py), implemented by [bridge.shifts](bridge.py). Choose \(a=0,-1,+1\) with probabilities \(b=.65,(1-b)/2,(1-b)/2\). Draw \(h\) from the wrapped Gaussian density \(p\) relative to uniform shift measure if \(a=0\), and uniformly otherwise. Set \(Y=X-ah/2\) and evaluate the midpoint \(M=Y\) and endpoints \(L,R=Y\mp h/2\). All electrons move by the same vector. For any density \(f\) write

\[
 D_f=bp(h)f_M+\frac{1-b}{2}(f_L+f_R).
\]

After summing over anchors the joint proposal is \(D_G/\int G\). Compute

\[
 W=\frac{\psi_L\psi_R}{D_G},\quad
 W_0=\frac{\psi_L\psi_R}{D_{\psi^2}},\quad
 U=\frac{W_0}{F_X}.
\]

The sampled-anchor comparator \(U\) and the conditioned weight \(W\) share every coordinate and shift. At fixed \(Y,h\), the conditional probabilities for the three anchors are proportional to \(bp(h)G_M,(1-b)G_L/2,(1-b)G_R/2\). Therefore \(\mathbb E[U\mid Y,h]=W\). The code checks this pointwise, reports the conditional variances of \(U\) and \(U B\), and checks the unguided denominator and local estimators against grid/bounded.integrate with a separate audit seed. Conditioning reduces the variance of a single unnormalized product with fixed endpoint observable. This fact alone does not determine the autocorrelation or the finite-run uncertainty of a ratio.

Since \(2|\psi_L\psi_R|\le\psi_L^2+\psi_R^2\), \(|W|\le1/(1-b)\). Similarly,

\[
 |W g_L\cdot g_R|\le
 \frac{|\psi_L|^2 q_L+|\psi_R|^2 q_R}{2D_G}
 \le \frac{c}{1-b}.
\]

The last bound targets the cross term. It leaves the endpoint Laplacians, relative signed weights and high-energy tails to be checked. The projection code rejects retained rows and endpoints with zero determinants. Singular rejected proposals during sampling are not counted separately.

## Energy, tails and interpretation

Set \(K=5\times10^5/(N r_s^2)\) and \(T_j=-K\Delta\psi_j/\psi_j\). Energies are µHa/e with the Ewald potential scaled by \(10^6/(N r_s)\). The endpoint observables are

\[
 T=(T_L+T_R)/2,\qquad E=T+V(X),\qquad B=T-K g_L\cdot g_R.
\]

The Ewald term is invariant under common translations. The projected kinetic identity gives \(\langle WB\rangle=0\) by integration by parts on the periodic products. The main entries E, T and B use ratios with weight W. oldE, oldT, oldB use U. diffE and diffB subtract those ratios with joint chain deletions. Unnormalized controls normDiff, centerDiff and rawBDiff average \(W-U\), \((W-U)(E+30956)\) and \((W-U)B\). All three expectations vanish. The fixed energy offset limits numerical cancellation. Absolute energy precision remains separate from the error in the paired comparison.

At the original anchor use \(u=1/F_X\) and \(B_X=T_X-Kq_X\). The pinned raw identity

\[
 u B_X=u(T_X+Kc)-Kc
\]

is checked pointwise. pinB reports the ratio, rawPinB its unnormalized numerator. The endpoint tail is \(\max(q_L,q_R)>10c\), chosen independently of the sampled anchor. The pinned tail is \(q_X>10c\). For each split the core and tail entries divide by the **whole** corresponding normalization, so they add back to B or pinB. The endpoint tail mass is signed and need not be a probability. Compare tail counts, both estimates, conditional variance, and the maximum weighted gradient product in kinetic units. Never discard extreme observations based on this split.

[stats31](../guide31/stats31.py) recomputes paired ratios after deleting each chain, retaining their covariance and checking positive denominators including start and time splits. Inspect lag estimates, block errors through 2048 for the full jobs, changes in charge modes, signed weight fraction, mean sign, weight tails, starts and paired time halves. Per-job flags mark selected three-SE excursions, low charge motion and poor signed conditioning. These are screening diagnostics with several correlated tests.

## Toy control

The --test mode writes motion/data/crystalGuideTest.json. With relative and translation coordinates \(u,x\), take

\[
 \psi=A(u)[\sin u+1.8\sin(2u)\cos x],\qquad A=1+.35\cos(2u),
 \qquad H=-\Delta+.8\cos(2u).
\]

Projecting in \(x\) gives \(A\sin u\). A 48-point shifted periodic grid per coordinate and shift integrates the trigonometric products after cancellation of the proposal. The proposal uses \(p(h)=1+.55\cos h\). The test builds the guide directly from amplitude derivatives and compares its conditioned signed integral with explicit projection and the derivative-square energy. It checks the pinned and projected kinetic identities, both unnormalized weights, the cross bound, and the conditional variance. Negative controls drop the envelope derivative only at the midpoint, omit the guide correction, or discard signs.

