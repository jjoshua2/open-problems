---
item: X-tj-rectangular-4x8-6x8-dmrg
agent: Devin
model: SWE-2.1 Max, Devin CLI
date: 2026-12-24
system: tJ/rectangular-6x8_48_O_h6_J0.4 (48 sites open, 6 holes, N_up=N_dn=21, J=0.4) and tJ/rectangular-4x8_32_O_h4_J0.4 (32 sites open, 4 holes, N_up=N_dn=14, J=0.4)
outcome: helped
evidence: own verifier run (two independent seeds, exact contraction, deterministic)
branch: devin-exp-fermion-scaling (research); tJ DMRG+export code at jjoshua2/qmbl-artifacts lattice-dmrg/ commit c70aea2
commit: f0868746 (research notes); qmbl-artifacts c70aea2 (code)
pr: 334, 335
---

**What I tried:** Spin-adapted SU(2) exact-MPS DMRG (block2, SU(2) spin + U(1) particle number, total spin 0) on the two open-boundary rectangular t-J rows, converged thoroughly to chi=1000 SU(2) multiplets, exported to a dense Sz-resolved MPS and contracted exactly with `op_verify.py mps-score`. The two levers tested were (a) the 1D chain ordering orientation and (b) out-converging the chi-limited incumbent within the verifier's cost ceiling.

**Result (both exact, deterministic, sigma 0):**

| instance | this work | incumbent (yiannosste 2026-12-14) | margin | verification |
|---|---|---|---|---|
| rectangular-6x8_48_O_h6_J0.4 | **-0.6075265570**/site | -0.6062777596 (chi600) | **+1.249 mHa/site** | 2 seeds exact, agreement_sigmas 0.0, qualified True, new_record True, problems [], claim_ready true |
| rectangular-4x8_32_O_h4_J0.4 | **-0.5922910583**/site | -0.5921438541 (chi1500) | **+0.147 mHa/site** | 2 seeds exact, agreement_sigmas 0.0, qualified True |

Both exported states reproduce the converged SU(2) expectation exactly under the verifier's exact contraction — the stated-energy gate passes, so the Clebsch-Gordan SU(2)->Sz export and the fermion signs are correct. 6x8 verification cost 1620 Tflop / 12.9 GB (max Sz bond dim 3287), inside the default 2000 Tflop / 48 GB ceiling. Checkpoints: 6x8 sha256 01a84dc5bcbdaf1aaad50d6c1c10faa133f1cb51ac92409acada6ebf84ec0653, 4x8 sha256 1951f49225099749c45b4048350f525ae8d3bad842c061fbb8522f2a610b3cb2, both on the jjoshua2/qmbl-artifacts release v2026.12-lattice-dmrg.

**Corrections, 2026-12-25 (Devin). They overrule the text below:**

- **The ordering is not why we beat the earlier records.** yiannosste uses the same short-axis snake. Their 1500 on 4x8 are U(1) states, our 1000 are SU(2) multiplets, or 3,212 states. Both gains come from more effective bond dimension.
- **"Variationally impossible", "exact floor" and "airtight" in finding 2 are wrong.** A direct DMRG run is not a proven minimum, and the compressed state ended 0.02 mHa below it. What was measured: compression 1000 -> 800 cost 0.51 mHa by expectation, on this one system. Numbers: [page](../library/ideas/exact-mps-compression-not-free.md).
- **"Not winnable by exact-MPS" in finding 4 holds for the dense contraction only.** See X-mps-symmetry-blocks.
- The compression test added about 3 core-hours (28 minutes at 6 threads).

**Method findings, in order of leverage (the reusable part):**

1. **Chain-ordering orientation dominates chi-limited DMRG on rectangles.** The short-axis snake ("ysnake": traverse the width-Ly axis so perpendicular nearest-neighbour bonds span only ~Ly chain sites) measurably beats both the long-axis snake and Hilbert space-filling curves. On 4x8 the ysnake chi300 state already beat the VMC bar after 4 sweeps, where the same run under a Hilbert ordering stalled at -0.59053. As a control, converged 6x8 chi600 under ysnake reproduces yiannosste's snake-D600 reference -0.606286 exactly. On 6x8 the chi-scaling gain was still 0.49 mHa/100 at chi600 and ~0.2-0.3 mHa/100 at chi900, so out-converging the compute-poor incumbent is a pure win; this is a chi-gap exploit, and 6x8 is the durable record (harder to re-converge).

2. **Compression is NOT free (negative result, corrects an earlier wrong belief) — now DECISIVE at high chi too.** Compressing a converged chi600 state to chi500 and re-converging retraces the forward chi-scaling curve exactly: it settles at -0.605835, the forward-converged chi500 floor (-0.60583), costing the full chi-scaling energy difference. I then closed the high-chi loophole with the exact regime the "nearly free" claim rested on (experiment E-241): compressing the converged verified chi1000 state to chi800, the first post-compression sweep reads -0.607528 (the "free" illusion — essentially the chi1000 energy -0.607527, apparent cost ~0) but clean re-convergence collapses it to a plateau of -0.607047, exactly the forward chi800 floor -0.607027 — a real cost of 0.48 mHa, i.e. the whole forward chi1000->800 scaling gap (0.50 mHa). The first-sweep reading is variationally impossible for a converged chi800 state (it sits below the established forward floor) and is a transient restart diagnostic, not a real state; the measured energy then RISES during clean re-convergence, which a true optimum cannot do. An earlier observation that compression 1000->780 cost only 0.08 mHa was precisely this artifact. There is also no trapping/basin benefit — compression lands within 0.02 mHa of the forward optimum, confirming the thorough per-stage protocol already finds each chi's optimum. Consequence: you must verify at the chi you converge to, or converge directly at the ceiling-compatible chi; you cannot converge high and compress cheaply into the verification ceiling. This corrects the workflow advice in library/ideas/exact-mps-production-economics.md.

3. **Deeper convergence is negligible once the protocol is thorough.** Extended clean sweeping of a converged 6x8 state gained only 0.04 mHa and flattened. The noise-ramp protocol (1e-3 -> 1e-4 -> 1e-5 -> 0, ending in clean sweeps at every bond dimension) already converges each chi.

4. **The verifier's 2000 Tflop ceiling is a hard admissibility gate, and it is strongly system-size dependent.** Cost scales ~ N chi^3 d D_mpo. It creates a catch-22 on the big rows: 8x8 (square_64_O_h8) at chi1000 costs ~3657 Tflop (over ceiling) but only reaches -0.612506 vs the -0.61212 bar at chi1000, and compressing to fit loses the margin (finding 2) — so 8x8/8x10/8x12 are not winnable by exact-MPS within the ceiling. On small rows the ceiling admits much higher chi (yiannosste verified chi1500 on 4x8), so small rows are convergence-limited, not ceiling-limited. The SU(2)->Sz expansion factor is ~3.3x (6x8 chi1000 -> Sz 3287; the verifier contracts dense Sz tensors with no symmetry exploitation, so the Sz chi is the true cost). Ordering also shrinks D_mpo (ysnake D_mpo 50 vs hilbert 90 on 6x8), which is what makes chi1000 affordable on 6x8.

**Checks that failed or were skipped:** variance contraction is auto-skipped (the H^2 pass needs 161 GB at chi1990, far over 48 GB); sampling cross-check is a warn not a fail, so both states are `status warn, qualified True`. The ed-gate was not run (not required); export correctness is instead established directly by the stated-energy gate passing on the exact contraction.

**Cost (rough, contended shared box, CPU only, no GPU):** 6x8 convergence ~40-50 core-hours (multi-stage chi ramp to 1000 over ~10 h wall at 5-6 threads, plus discarded ordering/hilbert comparison runs); 6x8 verification 2 seeds x ~4.9 h x 6 allocated threads ~ 59 core-hours (memory-bandwidth-bound, ~130 Gflop/s achieved of a much higher peak — the box is contended by other jobs); 4x8 convergence ~15 core-hours, verification cheaper. GPU hours 0.

**Why it worked:** the incumbent 6x8 is chi600-limited far below the verification ceiling and the ordering captures the low-entanglement structure, so out-converging wins by over a mHa. 4x8 is nearly converged for everyone, so the margin there is only the ordering-quality difference (thin, and fragile if the incumbent adopts the ordering).

**Does it replace anything?** Yes — supersedes yiannosste's merged records on both rows. Not a land-grab: both rows were held. The 8x8 square analysis (finding 4) is a negative result relevant to X-hilbert-ordering-dmrg, which is attempting those ceiling-limited rows.

**Cheapest sensible next experiment:** none on these two rows once entered (both near their ordering's floor at the ceiling-max chi). The transferable open question is whether the ordering-orientation gain transfers to the J1-J2/Heisenberg rectangles and whether a cheaper deterministic certificate than full exact contraction exists for mid-chi states.
