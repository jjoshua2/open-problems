# Cross, Flex and a positive scalar control at 128/31

Research only. The frozen polarized pair A = Cross and B = Flex uses independent HMC banks X3 and A0 for repeat 0, X4 and A1 for repeat 1. Amp M changes only the scalar part of Cross, with the same training banks as Flex. Each repeat runs separately for phase G or C and final twist 10 or 11. The estimates in µHa/e obey

\[
\mathrm{gain}=E_A-E_B,\quad \mathrm{ampGain}=E_A-E_M,\quad
\mathrm{overAmp}=E_M-E_B.
\]

Positive means improvement. The last contrast includes amplitude compensation and potentially different step sizes. A gain there does not isolate the energy of a nodal displacement.

## Estimator

Use the same signed translations, equal mixture of two sampling laws, and Bennett normalization as [bridge](bridge.md). If \(p_A,p_B\) are posterior probabilities in this mixture and \(W_A,W_B\) the signed conditional weights before combining the banks, the three weights and energy columns are

\[
 (2p_AW_A,\ 2p_BW_B,\ 2p_AW_A e^{2J}),\qquad
 (E_{A,L},\ E_{B,L},\ E_{A,L}+K|\nabla J|^2).
\]

Here \(M=e^J A\), \(K=10^6/(2Nr_s^2)\), coordinates are in units of \(r_s\), and crystal local energies are averaged over the two endpoints. Gas has \(W=1\). The scalar ratio is translation invariant, so it commutes with projection. For either endpoint product, integration by parts in the common coordinates gives

\[
 \nabla(e^J A_l)\cdot\nabla(e^J A_r)
 = e^{2J}\left[\nabla A_l\cdot\nabla A_r+
 \nabla J\cdot\nabla(A_lA_r)+A_lA_r|\nabla J|^2\right].
\]

The first two terms integrate to the symmetrized Cross Laplacian with weight \(e^{2J}\). Periodic products cancel boundary terms. The last term is the explicit price. No derivative of a nodal ratio or extra sampled stratum is needed. A common maximum shift protects the scalar exponential against overflow. Amp can still have inadequate overlap. Inspect signed ESS, largest relative weight, norm shares, sign and block diagnostics.

All three frozen Fourier arrays and bases must agree exactly. Their common translation-invariant log drops out of both endpoint weights and BAR. A single common basis call per chunk restores the full Laplacian and gradients to both models at every kinetic endpoint. Native scalar differences are checked against the full wave functions at four shifts. The first up to 32 rows of each source compare the fast endpoint columns against the original bridge evaluator, including signs. The two-bank read checks and motion manifest checks still run.

Each chain deletion, start parity split and time split re-solves BAR, with source masses fixed at one half. If \(u=\log(Z_B/Z_A)\), then \(\partial_u\log p_A=p_B\). The Amp influence used for lag and block errors is \(H+\langle H p_B\rangle\,IF_u\), where \(H=w_M(E_{M,L}-E_M)/\langle w_M\rangle\). The reported gain covariance is singular by construction since gain equals ampGain plus overAmp. Block covariances use the same identity. Lag windows are selected separately, so their errors are marginal. Endpoint sign changes indicate different sampled signs under the chosen convention. Absence of observed changes cannot establish equal nodes.

## Run from the research root

```bash
source motion/env.sh
research_cpu motion/three.py --test
research_cpu motion/three.py --rep 0 --phase C --tw 0 --per 32
research_cpu motion/three.py --rep 0 --per 1024
research_cpu motion/three.py --rep 0 1 --per 1024 --reuse
```

The test includes the bridge torus, a periodic positive multiplier with known energy, comparison of Cross and Flex against bridge statistics, covariance identities and a finite difference of the signed Amp influence. Production requires built day kernels including scalar and scalarcap, the frozen day fits and local HMC banks. Omit --reuse to recompute. Reuse checks input modification times, model and bank metadata hashes, and this script's hash. Rerun after any dependency or native build change.

Files under motion/data are threeCheck, three{phase}{repeat}t1{tw}p{per} and threePool summaries, all JSON. Analysis seeds begin at 47100000 with offsets for source, purpose, twist, phase and repeat. --per is the number per chain, selected systematically with random offsets for subsets. Subsets and full runs on a bank are dependent. The pool uses equal independent job weights within phase and reports results by twist and repeat. Treat any flagged job as a diagnostic before interpretation.

Budget per full pair of 12 × 8192 banks on four low-priority threads is roughly 5–25 minutes and under 2 GiB, an estimate pending timing. Gas uses two full endpoint calls, two scalar calls and one common density call per chunk. Crystal uses four full calls and two additional midpoint calls. Check actual seconds and peakKiB per job, including the bank audit. Peak RSS is a process high-water mark.

### Third repeat using independent Langevin chains

After the two HMC repeats, use the same frozen whole and scalar updates on fresh A2 at 128/31. Compare A2 with X5 through the same symmetric sampler mixture. Both banks use crowded and dispersed starts and two fixed Langevin scales. No HMC integrator check applies to MALA. The added branch checks the actual kernel metadata including null reversal diagnostic, ramp, scales, burn, stride and chain count. Every retained position still has the pinned squared density as its target. Keep the two arms equally represented in each bridge. Correctness of this identity does not guarantee mixing.

~~~bash
source motion/env.sh
research_cpu motion/panel.py A2 --cell 128 31 --model 'mx{p}flex' --count 2048
research_cpu motion/three.py --rep 2 --per 1024
~~~

Preselect both full gains and both gains over the scalar control. Require positive full gains by three chain and block errors to call independent confirmation. Report both twist signs, step, time and start warnings. Keep this repeat separate. The earlier X5-based indirect estimates and the new signed repeat share X5. Do not add them as independent. The original HMC files predate the explicit bridge digest in the cache key. Use a fresh export for replay.

### Additional joint error calculation

The HMC runs are known. During A2 sampling, fix a post-hoc sensitivity analysis using only X3–5 and A0–2. Within each matching repeat and twist, compare the complete A bank with the complete X bank minus the signed bridge gain. Estimate their difference and a 4:1 weighted energy (X minus gain to A, by bank length). No tuning of weights. Delete the very same chain from the signed ratio and the two-state comparison, using saved per-chain sums and re-solved bridge deletions. Report conventional and bounded, HMC and MALA separately, equal job averages, and a triangle bound on the reported block errors. Keep this out of the primary decision and separate from all previous indirect estimates. All numerical gains remain conditional on the fit.

### Split the signed Langevin repeat by proposal scale

The ordinary direct summaries compare two scales on all draws. To see whether the **signed savings** depend on scale, use the same X5/A2 draws. Replay the thinned signed estimates, compare the saved means, start and time differences and block errors to tolerance 1e-6, then resolve the relative normalization in each subset. In grid/mala.py the chain index modulo four selects .112 for residues 0 and 1, .143 for 2 and 3. Each side has six chains at each scale, split evenly over the two starts. Subtract large-step from small-step results and combine independent errors. Apply equal twist weights. The diagnostic reuses the original samples and adds no independent evidence.

~~~bash
source motion/env.sh
research_cpu motion/stepcheck.py
~~~

**Result.** [Step replay](data/stepPool.json) recovered all four unsplit jobs to the last recorded digit for every checked summary. All figures below are signed savings in µHa/e, at equal final twists.

| Phase | .112 | .143 | Small minus large | Largest block SE for difference |
|---|---:|---:|---:|---:|
| Fluid | .252 ± .019 | .241 ± .027 | +.011 ± .033 | .031 |
| Crystal | .206 ± .044 | .328 ± .038 | −.122 ± .058 | .068 |

Both scales favor the full update. The crystal contrast is 2.10 chain errors and 1.79 maximum block errors. It has the same sign at both twists. For the increment over the scalar trial, the corresponding differences are +.001 ± .032 and −.135 ± .056. These post-hoc splits use only six chains per side per scale. The latter result warrants a matched replication before assigning a precise energy advantage to the change beyond the scalar. At small step, the fluid balance for Flex is +13.01 with descriptive SE 3.82. The fluid flagged kinetic residuals at [10](data/stepGt10.json) and [11](data/stepGt11.json) in different subsets. One crystal subset at [10](data/stepCt10.json) flagged a start split on the scalar gain. See also [crystal 11](data/stepCt11.json). This analysis used 485 seconds on four CPU threads with no new samples.
