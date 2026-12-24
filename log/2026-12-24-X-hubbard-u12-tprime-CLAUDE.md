---
item: X-hubbard-u12-tprime
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
date: 2026-12-24
system: Hubbard, U = 12, 1/8 holes, periodic, next-neighbour hopping t'; 6x40 (105+105) at t' = -0.5 to -0.1 and 6x48 (126+126) at t' = -0.5 to 0.25
outcome: helped
evidence: own verifier run on three cells, own sampling on the others
branch: claude-u12-tprime-hubbard-20261223 (research/hubbard-backflow)
commit: a43153fbad14ebe3e3f4d9d13673476e53163ff6
pr: none yet, 13 entry branches (submit-hubbard-6x40-u12-tp* and submit-hubbard-6x48-u12-tp*-conditioned-backflow-20261224) wait for M; updates for #201, #202 and #203 prepared too
---

**What I tried:** Put t' into the conditioned propagator-backflow engine of Q-11, found the best stripe and filling for each sign of t' on 6x16 to 6x24, then trained a few steps at full size and walked from one t' to the next.

**Result:** energies per site from fresh chains (128 chains from random starts, 12,288 samples, a seed not used in training). The listed values are those of Marino, Becca and Tocchio (2022).

| cell | t' | ours | listed | lower by |
|---|---|---|---|---|
| 6x40 | -0.5 | -0.63574 ± 0.00020 | -0.6260 | 0.0097 |
| 6x40 | -0.45 | -0.63429 ± 0.00017 | -0.6240 | 0.0103 |
| 6x40 | -0.4 | -0.63166 ± 0.00017 | -0.6220 | 0.0097 |
| 6x40 | -0.35 | -0.62980 ± 0.00014 | -0.6202 | 0.0096 |
| 6x40 | -0.3 | -0.62865 ± 0.00016 | -0.6190 | 0.0096 |
| 6x40 | -0.2 | -0.62680 ± 0.00013 | -0.6187 | 0.0081 |
| 6x40 | -0.1 | -0.62623 ± 0.00017 | -0.6206 | 0.0056 |
| 6x48 | -0.5 | -0.63574 ± 0.00017 | -0.6261 | 0.0096 |
| 6x48 | -0.45 | -0.63345 ± 0.00016 | -0.6202 | 0.0132 |
| 6x48 | -0.4 | -0.63029 ± 0.00016 | -0.6162 | 0.0141 |
| 6x48 | -0.35 | -0.62865 ± 0.00013 | -0.6135 | 0.0151 |
| 6x48 | -0.3 | -0.62704 ± 0.00014 | -0.6118 | 0.0152 |
| 6x48 | 0.25 | -0.67002 ± 0.00014 | -0.6669 | 0.0031 |

**What decides the energy is the filling.** The number of electrons at each momentum across the ladder is fixed by the starting orbitals, and training can't change it. The best ones found:

| t' | charge period | electrons at momenta 0, 1, 2, 3 |
|---|---|---|
| negative, 6x48 | 4 | 48, 39, 39, 48 |
| negative, 6x40 | 5 | 40, 33, 32, 40 |
| 0.05 and 0.1 | 8 | 42 each |
| 0.15 and up, 6x48 | 12 | 36, 45, 45, 36 |

The reason is written out in [the formula page](../library/formulas/filling-per-momentum-labels-the-stripe.md).

**Better states for three live entries**, same method and measurement. Prepared as updates, waiting for M:

| 6x48, t' | here | live |
|---|---|---|
| -0.2 | -0.62463 ± 0.00014, period 4 | -0.61578 ± 0.00013, #203 |
| -0.1 | -0.62332 ± 0.00013, period 4 | -0.62203 ± 0.00011, #202 |
| 0.2 | -0.65936 ± 0.00011, period 12 | -0.65769 ± 0.00012, #201 |

**What failed:**

- Training at full size at t' = 0.1, from period 8: -0.6433 in training, level with the interpolated state in #199 (-0.64321). Period 12 at 0.15: -0.6492, above #200 (-0.65000). So the interpolation from 6x16 is as good as full-size training where the stripe is right. 0.05 not tried.
- Period 8 at strongly negative t': X-hubbard-terms-and-coupling found it stuck near -0.615 on 6x16 at t' = -0.5. Period 4 trains to about -0.6366 there.
- Period 8 at t' = 0.25: -0.6655(3) on 6x16, above the listed value. Period 12 with the right filling gives -0.6707(2) on 6x24.
- 6x40 with period 4 and 39, 33, 33, 39 electrons, an open shell: only -0.617.
- Tables trained at negative t' carried to positive t' stall above the listed value. Starting again from the U = 8 state works.
- New one-body terms on the period-4 state: a screen on common samples found nothing that takes off more than 4% of the variance.
- The jax version of the state is too slow for connected configurations with t', so the entries use the C++ host state.

States and parameters: `hubbard-u12-tprime/` in jjoshua2/qmbl-artifacts at c4f3641.

**Checks that failed or were skipped:** `logpsi-check` passes and local energies match the verifier on every state. One cell of each stripe type has passed two full verifier runs with the burn-in put back (131,072 samples each):

| cell | t' | run 1 | run 2 | combined | warnings |
|---|---|---|---|---|---|
| 6x48, period 12 | 0.25 | -0.669938(48) | -0.670016(39) | **-0.669985(30)** | heavy tails, Hill index 2.44 and 2.58 |
| 6x40, period 5 | -0.5 | -0.635841(62) | -0.635800(69) | **-0.635823(46)** | heavy tails, 2.85 and 2.95 |
| 6x48, period 4 | -0.5 | -0.635720(57) | -0.635586(62) | **-0.635660(42)** | none |

All three agree with our own sampling within one standard error. The other ten cells and the three updates have no full run yet. One takes 1.2 h (6x40) or 1.9 h (6x48) with two CPU cores.

**Extreme starts:** chains from all electrons packed as pairs, all holes in one block, and up and down spins apart come back to the energy and log psi of random starts within 30 sweeps, on 6x40 at t' = -0.5 and -0.1 and 6x48 at -0.5, 0.2 and 0.25 (`crowded.py`). On the way from spins apart, the single-precision engine reported a huge log psi for one configuration at each of -0.5, 0.2 and 0.25 (1.8, 982 and 1035). In double precision the same configurations have -363, -436 and -436, so it is rounding. The verifier works in double precision.

**Useful to anyone who runs `score` on a CPU host state:** the verifier rounds every configuration with `np.rint` before it calls the state. On int8 input NumPy does that in half precision, about 25 ns per number, so 0.9 ms per sampler step here and nearly a minute per block of local energies. Skipping it for integers changes nothing in the result. `entry/score_ck.py` on this branch does so, puts back the skipped burn-in, and writes a restart file, tested to give the same energy to all digits after a kill.

**Worth retrying under other conditions?** The two-body response of N-04 has not been tried at U = 12. On 6x32 at U = 8 it gave 0.0023 per site.

**Does it replace anything?** The earlier states of our own #201, #202 and #203, once updated.
