# Flex energies and signed gains at 128/31

Polarized triangular research cell at final twists 10 and 11. From the HEG research root run

~~~bash
nice -n 18 python3 motion/flex_result.py
~~~

[flex_result.py](flex_result.py) reads existing JSON only, using the Python standard library. It prints a table and creates `motion/data/flex_result.json` exclusively. Expect seconds on one CPU thread. Every triplet gives estimate, delete-chain SE and maximum block SE in µHa/e. The phase gap is fluid G minus crystal C. Negative favors G.

## Direct and paired measurements

The [Flex solve](flex.md) used X0–2 of frozen Cross for both the joint update and the scalar-only Amp control. [A0 and A1](data/gap128r31A0A1.json) measured the joint Flex trial by direct HMC with 12 chains of 2,048 retained draws per job. The conventional translation projection is primary. `bounded` changes the crystal shift estimator on the same draws. `B` and `boundedB` are kinetic-balance diagnostics.

The [signed three-state calculation](three.md) used 1,024 selected rows per chain from each of two independent banks, X3 plus A0 in repeat 0 and X4 plus A1 in repeat 1. X3 and X4 each have 8,192 draws per chain. `gain` is Cross minus Flex, `ampGain` is Cross minus Amp and `overAmp` is Amp minus Flex. A positive sign favors the second state. The code uses the paired uncertainties from the individual bridge runs. In particular, `overAmp` already includes covariance. The joint and scalar steps differ in compensation and scale, so this contrast cannot isolate a nodal energy.

`directAndBridge` retains all four repeat × twist combinations, two repeat means, two twist means and the equal-weight overall mean. For gains, `gap` is the extra saving in the fluid relative to the crystal. The calculation cross-checks direct and signed results against their original pooled records, including [fluid](data/threePoolGr01t01p1024.json) and [crystal](data/threePoolCr01t01p1024.json) by repeat and twist. Equal weights keep the design fixed. Errors from disjoint jobs add in quadrature at each matching block size before taking the maximum.

## Two post-hoc absolute estimates

For each phase $p$ and twist, let $g_p$ denote the signed Cross minus Flex gain averaged over the two repeats. For an independent baseline $b$, form

$$
\widehat E_{\rm Flex,p}^{(b)}=\widehat E_{\rm Cross,p}^{(b)}-g_p,\qquad
\widehat D_{\rm Flex}^{(b)}=\widehat D_{\rm Cross}^{(b)}-(g_G-g_C).
$$

`indirect` reports both phases and their gap by twist and overall, alongside the Cross baseline and its kinetic balance.

* `X5` uses only the last [Cross batch](data/gap128r31X0X1X2X3X4X5.json). This crowded-start MALA batch was outside the Flex solve and both bridges. `X5bounded` reuses X5 with the bounded crystal shifts.
* `guided` uses disjoint gradient-guided samples for both [fluid 13–14](data/guide13_14.json) and [crystal 0–1](data/crystalGuide0_1.json). Those runs also appeared in the [earlier kinetic checks](kinetic-results.md).

The baseline and gain are independent conditional on the frozen fits. Each indirect SE is their quadrature sum. Because the thinning and block grids differ, its block column combines their separate maximum block errors in quadrature. This is a conservative envelope over the reported block scales. **Do not average the indirect estimates with one another or with direct Flex.** The same gain enters each indirect estimate and includes A0/A1 draws. Direct Flex reuses those chains. A difference of indirect estimates cancels the common gain exactly.

The original [plan](plan.md) concerns Cross. The Flex analysis and choice to use X5 and guided baselines are post-hoc. X5 was chosen for disjointness, after previous analyses were available. Conditional errors omit fitting and selection uncertainty. No revised phase decision or thermodynamic inference follows from this digest.

## Checks and warnings

The audit validates model hashes, training lists, job identities, lengths, aliases, unique seeds and whole-chain coordinate digests. Each direct or guided bank enters the registry once. For each bridge the two original streams and path lists must match the claimed source banks. The audit separately reserves six analysis seeds per bridge. These are checks of archived metadata. The calculation does not regenerate paths or retest equilibration.

`audit.warnings` keeps the source alarms. They include the A0 fluid twist-10 balance, A1 bounded crystal twist-10 balance, X5 fluid twist-11 balance and X5 crystal twist-11 weight tail. The bridge flagged fluid balance in repeat 0 twist 10, a paired-versus-own time split in crystal repeat 0 twist 11 and an Amp gain start split in crystal repeat 1 twist 10. See `audit.bridgeChecks` for signed weight diagnostics, overlap and endpoint sign changes. Near determinant nodes the direct kinetic residual can have very heavy tails. A precise paired gain cannot confer that precision on an absolute energy.
