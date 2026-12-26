# Testing ideas on the current Hubbard stripe states

**Research comparisons, 26 December 2026.** Periodic square lattice, $U/t=8$, $t'=0$, 1/8 holes. All energy figures below use $t$ per site. The primary comparison uses the live eight-position state for [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) and the live single-position state for [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287). No submission branch changed.

## Current work

[Full 6×32 attempt](triple-pair/README.md) on the unfiltered weighted triple. The same two seeds were retained across two technical failures. At 18:58 UTC, the third attempt had passed the amplitude check, 256 warm-up sweeps per chain and the first local-energy check. It had recorded 2,048 of 131,072 samples on the first sampler. Both full scores are pending.

[The bare-action correction](ACTIONS.md) costs about half as much as the mixed step in a small standalone timing test. It gained 117 ± 16 on repeat 6×16 and 112 ± 11 on 6×32 in millionths of t/site. These reuse the archived bridge draws. The full mixed step gives the larger matched gain. See the same report for the unsuccessful sign-changing and smooth-cutoff trials.

[Changing the correction near cancellation](ENVELOPE.md) produced lower central estimates than mixed, with no clear benefit from flipping signs themselves. Those samples were reused. In the [fresh test](ENVELOPE_RESULTS.md), the change added **126.4 ± 38.4 on 6×16 and 31.8 ± 11.6 on 6×32** in millionths of t/site over mixed. Only 6×16 passed the incremental three-SE test. The full matched gains over #225 and #287 were 705 ± 97 and 949 ± 75. The absolute estimates are sensitive to reference drift.

[Acting only on strongly cancelling states](SPARSE.md) failed on both cells. On 6×32 the costly region had 0.04% of the trial norm but represented 1.06% of the legal hop targets on the latest sample. Count both when projecting cost.

## How many stripe positions to use

[Matched comparisons and limits](BRIDGE.md) favor using the weighted 6×32 triple for the next full verification. On 6×16 the eight positions have a resolved edge over four. The fitted step helped across seeds, while a stronger response ratio failed the two-cell test. See [the arrays and checks](BRIDGE_REPLAY.md) and [timings for selective evaluation](selected_timing.log). The 6×16 first seed and the preplanned longer repeat are shown separately. The [earlier direct test](DIRECT.md) below remains the absolute comparison for the raw triple.

## Direct sampling and transfer

Start with [direct sampling](DIRECT.md) and [replay instructions](DIRECT_REPLAY.md). The unfiltered weighted 6×32 triple measured **−.759009(94)** per site in 16,384 draws. It cleared the three combined SE research threshold versus #287. The fixed .06 step lowered the eight-position 6×16 parent by .000415(25) and the three-position 6×32 parent by .000431(23) on matched samples. A fitted curve improved both further. The [two-output host](pack_inverse.py) captures a smaller gain using the same determinant calls. These direct samples are separate from the full verifier attempt.

**Rebuild orbit.so** before running research energy tests. Repeated singleton calls in the old wrapper could reuse stale data. The [audit](CACHE.md) found no change to 83,328 archived energy evaluations.

For finite controls see the [160-case benchmark](BLOCKS.md) and [integer proof](RIVAL.md) that a spin-3 state with zero residual loses to a spin-2 trial. The new basis can be reused across U.

## Earlier reweighted comparisons

The [longer warm-up replication](LONGER.md) used a single-component sampler. The eight-position 6×16 state with the smaller .06 bounded step gained 0.000399(61) per site against #225. On 6×32 the [unfiltered three-position host](JOINT_REPLAY.md) gained 0.000285(61) against #287 using weights 1, √2, 1. Two or eight positions with a .06 step gained 0.000726(71) and 0.000907(172) respectively. A full filtered score remains expensive. The [pinned two-position run](pair-evidence/README.md) is incomplete. The [earlier screens](JOINT.md) are separate.

The [three-action estimator](SUBSET.md) samples the components needed for the energy of linear sums. [Endpoint averaging](EDGE_CONTROL.md) tested a different way to reduce the variance of the nonlinear screen. Both have archived replay data.

## What the small cells taught us

The [forecast test](GAP.md) covered 108 new exact-diagonalization references. Its largest miss led to the [complete 4×3 spin sequence](CROSSINGS.md), with two certified crossings. The [spin scan](SPIN_SCAN.md) compared starting sectors on 273 cases. An [error lower bound](ERROR_FLOOR.md) shows when the original forecast is already contradicted by a competitor.

The [exact competitor at −.35](RIVAL.md) led to the [complete spin sequence there and a saturation formula](SATURATION.md). On this six-electron torus, the midpoint of the two endpoint thresholds overestimates saturation at −.325 by .49859 in U. The [complete two-curve result](FIRST_CURVE.md) extends 0 → 2 → 3 to every hopping in [−.35,−.30]. Run `python first_phase.py -0.325 6` for the ground spin or `python first_uniform.py -0.325` for the lower transition.

The [derivative checks](SPIN_WIDTH.md) show that both boundaries curve upwards and the spin-2 interval grows strictly as diagonal hopping increases.

## Original bounded-step test

Apply one bounded step to the **entire** wavefunction, including the response and, on 6×16, all eight stripe positions. Set $L$ equal to the site count, $b=L E_{\rm ref}$ and $u=(H\psi)/\psi$ in **total** hopping units. Use

$$
\phi(x)=\psi(x)[1-a\tanh((u(x)-b)/1.5)] .
$$

The primary $a=0.06$ changes amplitudes by at most 6%. It passed the three-chain-SE improvement test on each of two independent runs for both cells. Positive gains below mean lower energy. All uncertainties are **one** delete-a-chain jackknife SE. [Raw estimates](estimates.csv) use the opposite convention, candidate minus baseline.

| Cell | Published entry value used for the center | Gain on 735 | Gain on 791 | Pooled paired gain | Pooled absolute energy of the candidate |
|---|---:|---:|---:|---:|---:|
| 6×16 | −0.760047(24) | 0.000437(53) | 0.000426(58) | **0.000432(39)** | −0.760391(240) |
| 6×32 | −0.758635(20) | 0.000356(53) | 0.000396(84) | **0.000376(49)** | −0.759281(366) |

The pooled parent estimates on these same samples were −0.759959(236) and −0.758906(342). The measured **difference** is more precise because most of the sampling noise is shared. Do not subtract the last column from the published entry and quote that as the paired gain. The entry figures are the teams' own full-budget verifier runs, with tail warnings. They are distinct from these screens and from official leaderboard measurements.

* Replacing every hopping penalty by its absolute value still gave estimated gains of **0.000290(46)** and **0.000340(47)** at 0.06. This tests whether the sign-dependent part is doing all the work. It is a statistical check.
* Doubling $a$ to 0.12 gained **0.000680(115)** on 6×16, but 0.000366(133) on 6×32. The 6×16 result repeated on both seeds. The extra step lost the sign-agnostic margin and did not reliably improve 6×32 over 0.06. Prioritize the smaller common step.
* [Proof and estimator](THEORY.md). There is a sufficient step that cannot raise the exact variational energy and is strictly improving if the supported local energy varies. Its guaranteed sizes are much smaller than the empirical ones. The proof and the energy-gain estimates are separate claims.
* [An additional two-position 6×32 screen](TWO.md) tests an alternative with an inexpensive exact amplitude. The [grouped builder](GROUPED.md) is the priority for full verification. It uses the same parameters as #287.

## Where the earlier ideas broke down

[Small-cell result](../hubbard-shell-sectors/README.md). The selected free shell contains $k_x=\pm\pi/3$ and $k_y=\pm5\pi/8$ on both cells. One state per spin in this fourfold set is occupied in a free filling. The trained determinant mixes spins. Its checkpoint contains the occupied columns, not a unique underlying one-particle Hamiltonian. Orbital eigenenergies cannot be recovered from those columns alone.

Let $A$ be those orthonormal occupied columns and $F$ a real basis for the eight free shell spin modes. The eigenvalues of $F^TAA^TF$ were four copies each of 0.288440 and 0.312790 on 6×16, 0.284764 and 0.309734 on 6×32. These are squared projection lengths before the configuration-dependent gates. There is no isolated occupied free product to swap out. For each eigenvector $u_i$ with eigenvalue $\lambda_i$, form an occupied direction $O_i=A^TFu_i/\sqrt{\lambda_i}$ in column coordinates and an empty direction $V_i=(I-AA^T)Fu_i/\sqrt{1-\lambda_i}$. Evaluate $A+V\,\mathrm{diag}(t_i)O^T$ for $\pm0.05$ with the groups tilted in the same or opposite direction. Each evaluation rebuilds the smoothed orbitals and response. Common changes in determinant normalization are retained in the finite differences. [Directional tests](directions.csv) use the Hermitian first variation along odd and even combinations of these tilts. Parity there refers to reversing the tilt, **not** total spin.

The held-out orbital test used $f=1-0.06\tanh[(\psi_+-\psi_-)/(0.4\psi)]$ for the common tilt. It gave a 0.000041(28) gain on 6×16 and a 0.000041(28) loss on 6×32. Some single edges carry more than a quarter of the absolute orbital cost. These samples do not justify this restricted step. They do not rule out a full multi-determinant optimization or a change of nodes.

[Cheap control](cheap.csv). Fit 22 translation-invariant features of charge, spin, holes and doublons on 701 with regularized quadratic penalties, then evaluate a fixed bounded multiplier without computing a local energy at inference. On training data it gained 25(8) and 71(15) millionths. On held-out data it **lost** 6(6) and 22(13) millionths. This post-hoc test supports spending effort on features of the off-diagonal response. Repeating the same local counts with weaker regularization is a poor bet.

## Sampling and limits

* [Design frozen before reading the 735 and 791 effects](https://github.com/jjoshua2/open-problems/blob/e11bb20acff4b3bd77e68408e6721ee1b3747f8a/research/hubbard-response-edges/DESIGN.md). The 701 exploration used 24 chains × 48 draws after 70 sweeps. It informed the step choice. Each holdout used 20 chains × 32 draws with respectively 90 and 110 sweeps of burn-in. Starts were independent random fillings. Three sweeps between draws, $L$ attempted moves per sweep, 30% exchange proposals. The single-stripe sampler separates the determinant/Jastrow and response acceptance tests. Rebuild after 80 accepts.
* For each 6×16 draw evaluate all eight signed shifts, including the parity of each translated spin sequence, and use the orbit-mixture weight. For 6×32 the primary test uses the unshifted entry. A uniformly drawn allowed hop on one uniformly selected parent per block of two costs 320 additional local energies per holdout per cell (one per three for 701). The random hop belongs only to the comparison. The corrected amplitude itself is deterministic. Numerator and denominator sums enter one ratio per state. Chain jackknifing preserves within-chain correlations. Weight ESS fractions in the table are concentration diagnostics only.
* Early and late halves of the pooled primary comparison gained 424 and 438 millionths on 6×16, 334 and 418 on 6×32. Removing any one chain retained at least 418 and 347 millionths to rounding. The largest edge accounted for up to 13.5% of the absolute primary edge sum in a holdout. The largest absolute local energy per site was 3.48 on 6×16 holdouts and 1.04 on 6×32, with 16.43 on the exploratory 6×16 set. Opposing shifts can almost cancel. No sample was trimmed. Rare tails, imperfect equilibration and finite ratio bias remain possible. [Diagnostics](diagnostics.csv).
* [Validation](check.log). Rebuilt both original PR hosts. Explicitly summed all 228–470 allowed signed hops on four configurations per cell. The maximum error in energy per site was below $8.1\times10^{-13}$. Eight-site translations recovered the sampled signs. Fresh vs sampled log amplitude drift was below $1.3\times10^{-10}$. The true filtered log amplitude was checked separately on eight inputs per cell. The [finite controls](exact_edges.csv) test two parents on all 165 small cases.
* Only the paired **research** screen has been done. A full filtered amplitude requires a full local energy. Naively a scorer expands the corrected amplitude on hundreds of connected configurations per sample. The one-edge estimator bypasses this cost only for research comparisons. The slow reference in [candidate.py](candidate.py) rejects singular component inverses and exact cancellations and has no production node fallback. Do not submit it as-is.

## Replay

Use a checkout of the study with the binary archives intact. From this directory the following needs only NumPy. It reconstructs the tables, including the chain jackknife uncertainties, from the stored numeric arrays.

~~~sh
sha256sum runs.npz
python3 analyze.py
python3 cheap.py
python3 two.py
~~~

[runs.npz](runs.npz) SHA-256 `09f76e29cdfe4579fab978455c012186d045cd17e45290026e15c004f34c2ccd`. Prefixes give long side and seed. `_x_X` contains site occupations (bits 1 up and 2 down), `_x_ll` the sampler log magnitudes, `_o` the orbit array with final dimension log magnitude, sign, energy per site. `_edge_rows` identifies parents, `_edge_m` stores allowed count, hop sign, endpoints and bit, `_edge_o` holds the neighbors. `_v` is an orbital change, `_shell` a bounded tilt. The archive contains every retained draw. Repeated identical 701 work at startup was counted once. An attempted 32×701 summary before the parent archive was complete triggered its shape assertion. Both complete arrays are used here.

To re-run the simulation in a separate clean directory use `bash reproduce.sh`. Run `python3 two.py --resample` afterward for the extra orbit measurements. The input script checks the exact weights and source hashes. It uses the [6×16 implementation](https://github.com/jjoshua2/open-problems/tree/1a5ebc0d3ff9a1f08aafe648dc9be122e74bf2a9/research/hubbard-response/entry/6x16-shift-sum) for both single-copy energy kernels and the [6×32 entry](https://github.com/jjoshua2/open-problems/tree/b8db95040017c7b4c5ddfde45191818cd5e0a240/research/hubbard-response/entry/6x32) for the second set of weights and direct host check. The implementation uses a NumPy wheel with ILP64 OpenBLAS on Linux and a C++17 compiler with OpenMP. Tested on Xeon 8573C, g++ 14.2, Python 3.12.16, NumPy 2.3.5, SciPy 1.17 for the finite controls. Different math libraries or processors may change Monte Carlo paths.

Read [verification guidance](../../VERIFICATION.md) and [the checkpoint audit](../../audit/scope.csv) before follow-up. Both PR heads match the audited hashes with the warm-up fix described. The experiment uses its own sampler. No scorer or upstream submission is modified.
