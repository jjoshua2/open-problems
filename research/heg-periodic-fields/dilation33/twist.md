# Most of the twist response is in the fluid at 128

At radius 33 the 128-electron polarized fluid is **1.058 ± .241 µHa/e higher at twist 11 than at 10**. Re-evaluating both boundary conditions on the floating crystal paths gives **−.027 ± .046** for its corresponding difference. Combining the independent phases gives +1.085 ± .246 for the change in the fluid-minus-crystal gap. This is a response on one finite torus. Keep the [original mean gap](README.md) of +.242 ± .164 and the original direct twist results.

Every difference on this page uses **11 minus 10**, in µHa/e. The [plan](twist-plan.md) was fixed after the direct results. [Crystal estimates](data/twist.json) and [joint contrast](data/twistGap.json) reuse the Local paths. The two gap estimates in this table are correlated.

| N | Direct fluid | Direct crystal | Direct change in gap | Paired crystal | Change in gap with paired C | Max block SE of last |
|---|---:|---:|---:|---:|---:|---:|
| 64 | +.364 ± .297 | +.306 ± .288 | +.057 ± .414 | +.089 ± .155 | +.275 ± .335 | .367 |
| 128 | +1.058 ± .241 | +.233 ± .223 | +.824 ± .329 | −.027 ± .046 | +1.085 ± .246 | .257 |

The two 128 C repetitions agree but the response is unresolved. The interval using three times the larger of chain and maximum block error is [−.165, +.112]. It extends beyond ±.10, so the predeclared small-response test also stays open. The observed response of the gap exceeds four errors for this estimator. Its sign favors the fluid at 10 relative to 11. It cannot identify a thermodynamic transition. Twist averaging and finite-size controls are essential here.

## Symmetry and the noninteracting reference

The [integer calculation](twist33.py#L28) enumerated the 12 triangular lattice symmetries. At 64 all 12 preserve the cell and four map these twists. The 60° rotation matches the occupied sets. On 12 configurations per phase and a common shift of each, the signed fitted states agree under rotation. The log-amplitude spans were below 1.4e−12, maximum gradient discrepancy 1.14e−10 and kinetic discrepancy below 8.4e−10 µHa/e. Neither phase changed sign on any of the rotated pairs. Thus zero response is an analytic control for the symmetric family. Pointwise checks support its implementation.

At 128 only identity and inversion preserve the torus among these operations, and neither maps these twists. Occupied free shells have a positive gap at each twist. The [exact free-shell calculation](data/twistControls.json) on this cell gives −.712 kinetic and −14.302 exchange, total **−15.014** in the free determinant under the interacting Hamiltonian. The Madelung term cancels. Direct pair sums and independent reciprocal-lattice occupation counts agree. At 64 both terms give zero difference. The free determinant predicts the **opposite sign** from the measured 128 fluid twist response. Neither subtracting it as a shell correction nor applying it to the crystal is supported. The measured T and V differences for G128 were +.97 ± 1.78 and +.09 ± 1.77. Their covariance is crucial. It is premature to attribute the interacting response to either part separately.

## Signed bridge

Use two positive proposal laws with the same midpoint and displacement domain and the signed projector at each twist. Reconstruct the entire shift sequence before decimating. The sampling guide includes the midpoint and both endpoints. For the equal-source mixture solve the Bennett equation for the relative normalization. For each model multiply its own conditional signed projection weight by twice its own posterior probability. Average its diagonal energy with these weights and divide by its own signed mass. The single-particle boundary sign occurs twice in each endpoint product. Both crystals have the same primitive translation cell, tested by the [signed wrap and primitive shifts](sample.py#L167). This extends the diagonal comparisons of the [earlier bridge](../motion/bridge.md) to two boundary conditions. The mixed kinetic identity in the [density comparison](dilate.py) requires matching boundary phases and was omitted.

Two independent guided repetitions use every other production observation. Each repetition has two sources with 12 chains × 2048 retained points each, totaling 196608 across both sizes and both repetitions. Refit the normalization on every deletion, leaving 11 × 2048 in that source and all 12 chains in the other. The full block analysis always uses 24576 per source. Crystal widths 4 to 1024 correspond to 8 to 2048 raw cycles in the fluid. No observations are lost to incomplete blocks.

| Card | Direct on subset | Paired | Largest block SE | Overlap | Largest squared influence | Wall s |
|---|---:|---:|---:|---:|---:|---:|
| [64 r0](data/twist64r0.json) | −.258 ± .584 | −.185 ± .246 | .238 | .9904 | .210 | 373 |
| [64 r1](data/twist64r1.json) | +1.419 ± .564 | +.362 ± .187 | .209 | .9903 | .157 | 334 |
| [128 r0](data/twist128r0.json) | −.235 ± .367 | −.027 ± .071 | .064 | .9981 | .242 | 742 |
| [128 r1](data/twist128r1.json) | −.097 ± .438 | −.026 ± .059 | .056 | .9981 | .261 | 775 |

At common width 512 retained steps the pooled C SE are .151 and .041. The direct subset minus paired discrepancy is +.492 ± .361 at 64 and −.139 ± .289 at 128. Paired pooled start contrasts are +.018 ± .324 and +.008 ± .094. Early minus late gives +.261 ± .316 and −.010 ± .072. At each size the 48 single-chain deletions give ranges [.030, .149] and [−.039, −.003], respectively. No reversal, despite uncertain means. The two 64 independent point estimates differ in sign, as can occur around zero. The kinetic balances (11, 10) are (−2.74 ± 3.58, −4.25 ± 3.90) and (+2.28 ± 2.63, +2.95 ± 2.64).

Retain all four influence flags, five points. Independent signed finite differences at both ends of both states at .001 agreed on each endpoint-averaged kinetic energy within .00078 µHa/e. The original diagonal weights, energies, kinetic terms and balance were recovered with normalized errors below 9e−11. Both potential evaluations agreed within 1.1e−10. The label swap passed. On the finite control, dropping signs would change the two expectations from .60 and 1.846 to 1.48 and 2.683. In the real tests, mean sign ≥.957, signed ESS fraction ≥.528, largest normalized absolute weight <.00126, autocorrelation 1.03–1.78 decimated steps, ESS/s per source 17.8–71.6, influence variance 78–3331 (µHa/e)². The peak influence remains important despite high overlap.

## Reproduce

[Independent reservation](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-twist33.md). The [control and measurement code](twist33.py) was frozen at 43fe838d61fa0896671573035a0d26b70a211ee1. Launch index 487e46b46f90f8beb457707562aec8f4a624d0f8. From the original [research environment](replay.md), run the last two commands without banks to check the recorded results. In a disposable copy with the original Local banks and no twist*.json outputs, run the whole sequence, adding --save to the final command.

```bash
source flex24/env.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=dilation33:range12:$PYTHONPATH
run_heg dilation33/twist33.py controls
run_heg dilation33/twist33.py measure
run_heg dilation33/twist33.py reduce
run_heg dilation33/twist_gap.py
```

CPU 16,18,20,26 nice 19, no GPU. 2228.11 s including controls and main reduction, 2.16 core hours, peak RSS 368140 KiB. For ±.10 at three SE if the true response vanishes, plan at least twice the current effective sample size and verify independent batches. This is a precision estimate, sensitive to influence tails. A third commensurate shape would be more informative about melting.
