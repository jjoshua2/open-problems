# Trained gas states and the four-hour target

**December 29, 2026.** Use the [pinned verifier](../../VERIFICATION.md) for scores. The
[experiments](https://github.com/jjoshua2/verifier/pull/15) are merged in the verifier fork.
[Claude's CPU kernels](https://github.com/jjoshua2/verifier/pull/14) and the changes
for [faster proposals and tighter checks](https://github.com/jjoshua2/verifier/pull/16)
and [parallel packaged checks](https://github.com/jjoshua2/verifier/pull/17) are review
work. They are outside the bundled runtime. This study produces **no verified pair**.

## Can 184 electrons fit?

For `HEG3D/fcc_184_P_161_23_80` the answer depends on which calculation needs to fit.
The launcher cap is per score. Budget for the entire pair and for checks after sampling.
**A four-hour pair has not been demonstrated.** Even the best combined projection here
needs about six hours sequentially before startup and other gates.

| Conditional cost in hours | All-electron moves | Single-electron moves | Sequential sum |
|---|---:|---:|---:|
| Draft #14 sampling and compiled energies only | 3.24 | 6.98 | 10.22 |
| With #16, sampling and compiled energies only | 1.57 | 2.82 | 4.39 |
| With #16 and the serial kinetic replay probe | 4.84 | 6.09 | 10.92 |
| With #16 and #17, four replay workers | 2.43 | 3.67 | 6.10 |
| Same, using the first uniform-start tuning windows | 2.45 | 3.97 | 6.43 |

These are sums of component timings from different runs. The last two rows retain both
packaged methods on **256 rows per score**, 65,536 retained samples, 128 chains, thinning 184
and the adaptive burn rule. Both samplers in #14 record the **same compiled forward Laplacian**.
They provide accelerated evidence only. A full independent finite difference on every
sample costs more, as measured below. No row of this table includes compilation, the
two start and eight first-block energy checks, repeat checks, continuity, compression,
other gates, persistence, or extra burn. The remaining two minutes in the last single-electron
scenario are inadequate for planning. The first windows have not reached equilibrium.

**Next performance target.** With four replay workers the local energies and closing
kinetic calculations together cost an estimated 1.93 hours. Even if the local
energies were free, the moves alone project to 4.17–4.49 hours. At today's energy
and replay costs, the moves must become another 2.02–2.17× faster for a sequential
four-hour pair. If other checks and setup need 30 minutes the target becomes
2.66–2.87×. That half hour is a planning scenario. Time it on the target CPU.
Run a paired comparison before extending to a long job.

Run `python audit/trained-gas/estimate.py` from the index. It uses the archived step
sizes 1.28879 and 20.29101 bohr, hence 13,350 and 677,150 burn moves rounded up to
50, followed by 94,208 moves each. A different final step changes the burn.
The [uniform-start test](adaptive61.json) substitutes the mean cost of windows 2–16
after one cold window and keeps the forecast move counts fixed. Peak RSS in this probe
was 396,504 KiB. No hardware speedup transfers automatically to a different worker.

### What got faster

[Matched timings](draft61.json) compare verifier [000addfe](https://github.com/jjoshua2/verifier/tree/000addfeac7da9a668db3205ef08de0a3c0e1bcb)
with [b543c206](https://github.com/jjoshua2/verifier/tree/b543c206cf05ecb37572848897507fbedcb797ee/experiments/heg_replay).
Eight OpenMP threads, one BLAS thread, AVX-512, Linux, GCC 14.2, x64 JAX 0.8.3,
shared Xeon Platinum 8573C. Medians of three paired windows include JAX draws and kernel calls.
The machine was shared throughout, and there was concurrent work during parts of the tests.

| Milliseconds per 128-chain move | Draft | Candidate | Speedup |
|---|---:|---:|---:|
| Single electron, 50-move windows | 33.15 | 13.11 | 2.53× |
| Single electron, 184-move windows | 25.90 | 10.84 | 2.39× |
| All electrons, 50-move windows | 59.03 | 23.11 | 2.55× |
| All electrons, 184-move windows | 110.41 | 51.00 | 2.16× |

The candidate uses vector sine and cosine with scalar tails, preserves nonfinite checks
and partial pivoting, and blocks the trailing matrix update. The tighter Ewald split
cost extra time per energy. On 16 ordinary archive rows the maximum total discrepancy
against packaged reverse-mode energies fell from 4.69e−9 to 7.11e−14 Ha per cell.
All 20 kinetic terms were within 3.17e−13 Ha. Each move family matched all 8,192
individually replayed decisions. Longer batched calls matched final positions and counts.
The candidate also rejects nonfinite references and invalid signs and prevents the
one-per-hundred energy allowance from excusing one error among two or eight rows.

[Serial](closing61.json) and [four-worker](workers61.json) cost probes use the
[trusted packaged state](https://github.com/jjoshua2/open-problems/tree/37437346e2616960fd8d894b0201b7665a86f4bd/research/heg3d-fcc/claude-q15)
in process, singleton chunks. Billed two warm rows serially or two groups of four
concurrently. Both exclude a separate cold call per method. Times project to 3.27 or
0.85 hours per score for the two methods together. Peak process RSS rose from
510,556 to 631,304 KiB. These small probes used different rows and host load.
[The gate implementation](gate61.json) at [a86d4322](https://github.com/jjoshua2/verifier/tree/a86d432280148dfcfc275c5615c3446d531ab5b0/experiments/heg_replay)
reproduced both ordered vectors exactly on the first four rows. The cold call took
118 seconds. No production gate outcome can be inferred from four rows.

### Small integration test

[fixture.py](fixture.py) runs the synthetic 7+5 electron fcc state from the draft tests.
Use a separate trusted verifier checkout for each revision. From this directory set
`PYTHONPATH="$repo:$repo/tests"`, `OMP_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=1`,
`MKL_NUM_THREADS=1`, `JAX_ENABLE_X64=true`, `JAX_PLATFORMS=cpu` and `OMP_WAIT_POLICY=passive`.
Run `python fixture.py 1` on the draft at 000addfe and `python fixture.py 4` on the
local merge of b543c206 and a86d4322. Its Git tree is
`c236326799d54bdec3cf83002e216494b96a8f0c`. The candidate revision field refers to the
local integration commit. Each run uses the same two fixed seeds, 128 chains,
32 draws per chain, chunk 16 and the full 256 closing rows. Both use the direct
in-process test function. Keep this separate from the real trained-state timings.

The [first candidate run](tiny61.json) retained the overall failure status and
two numerical checks. The [same-seed diagnostic replay](combined-tiny61.json)
and [draft control](base-tiny61.json) retain the other gates as well. The replay
adds no independent evidence. These are shortened integration tests on an artificial
state. All four numerical checks on 256 positions passed in both builds, with zero spared
rows. Both builds still failed overall. R-hat was 1.1958 and 1.2089 on the two
samplers, above 1.05. Both reported effective sample size and mode warnings.
The mean energy differed between builds by at most 3.18e−11 Ha/e. Replaying
the candidate gave identical means and SEs. The failed runs have no standing as scores.

The combined checkout passed 29 focused tests. A broader single-core kernel test
selection was interrupted after 13 tests while the shared machine was under memory
pressure. No complete verifier suite or full-budget 184-electron pair is claimed.

### Independent energy at every retained position

A separate [4,096-position block](block61.json) used the [archived cached move and signed
stencil](../incremental/README.md) with the new trailing update. Each position has
1,104 signed displacements from a common center, independent gradient and potential,
and a separate analytical energy for comparison. Total cell error over the block reached
1.36e−6 Ha, signed mean −9.36e−9 Ha. The gradient kinetic term agreed within 1.12e−16 Ha.
Peak RSS was 136,452 KiB. This tests deterministic calculations on correlated positions.

- Burn projection 2.52 h from sixteen 50-move windows at fixed step on tiled starts.
  The 32 consecutive retained slices project to 0.27 h of production moves plus 1.28 h
  for the independent energies. **4.07 h for the second sampler alone**, 18.29 process
  CPU hours. This experiment uses the archived C++ RNG. Add gates, setup and other overhead.
- [Panel timings](panel61.json) and [rebuild checks](decisions61.json) use the
  [offline source and commands](https://github.com/jjoshua2/verifier/tree/f5db30b34ae77d8b9087568826c421c903e9d292/experiments/heg_replay).
  Both variants matched 32,768 decisions each, 16,210 accepts, 4,102 minority-spin proposals,
  128 cache refreshes and both near-contact sign tests. Vectorizing the pivot search
  as well gave no clear benefit. Preserve the existing crowded-row warning, with worst
  absolute finite-difference error 1.04e−3 Ha on the four compressed positions.

## Did the variance reduction transfer?

**Do not reuse the 14-electron determinant speedup on these checkpoints.** The
[earlier calibration](../variance/README.md) gained 2.54–2.86× after paying for a pilot.
Here all four estimates were worse than raw sampling once the pilot and gradient
pass were charged. Even free controls would fall short of the twofold goal on these trials.

| Trained checkpoint and seed | Raw µHa/e ± chain SE | Adjusted µHa/e ± chain SE | Paired shift in SE | Raw / adjusted variance | Efficiency with pilot |
|---|---:|---:|---:|---:|---:|
| [114 square, rs 30](trained2.json) 292800 | −31957.64 ± 1.13 | −31958.33 ± 1.12 | −3.33 | 1.010 | 0.51× |
| 114 square 292900 | −31960.35 ± 1.47 | −31960.39 ± 1.49 | −0.17 | 0.972 | 0.46× |
| [184 fcc, rs 80](trained3.json) 293800 | −9424.93 ± 0.70 | −9424.94 ± 0.68 | −0.03 | 1.066 | 0.42× |
| 184 fcc 293900 | −9424.55 ± 0.76 | −9424.46 ± 0.74 | +0.72 | 1.036 | 0.41× |

Each separate pilot used four archived starts × eight chains × 16 retained positions.
Each holdout used six different starts × eight chains × 16 positions with fixed slopes
and fresh seeds. Descendants share their starting positions. Grouping them into just
six parent means gives efficiencies 0.57, 0.60, 0.32 and 0.44. The first 2D shift was
−0.691 ± 0.208 µHa/e, or −3.89 grouped SE. The other seed did not reproduce it.
This fails the predeclared shift check. Neither this excursion nor a short chain can
establish bias. No score or uncertainty has been adjusted.

The [2D](calibration2.jsonl) and [3D](calibration3.jsonl) calibration draws set the
steps before the trials. Use nonsingular same-spin and opposite-spin pair fields in
2D, adding the bounded radial field in 3D. The fields vanish at the inradius.
2D used the compiled Langevin sampler with step parameter 12, burn 96 and thin 8.
3D used Hamiltonian moves with five updates at nominal step 4, burn 32 and thin 2.
Acceptance was 65–66% and 77–78%. These short diagnostic runs started from archived
positions. They do not test the verifier's full warm-up or establish mixing.
Excluding the pilot, efficiency by chain was still just 0.93–0.94× and 0.70×.
Timings omit compilation and use four OpenMP threads per state on disjoint CPU sets.

[Commands and fields](https://github.com/jjoshua2/verifier/tree/f5db30b34ae77d8b9087568826c421c903e9d292/experiments/controls)
pin the [2D archive](https://github.com/jjoshua2/open-problems/tree/6d7eb07f0cf95efee78fc71d1397a9fcdfdde990/research/heg2d-ladder/claude-pair-motion)
and 3D archive above. [2D](check2.json) and [3D](check3.json) directional derivatives
agree within 2.83e−9 and 7.80e−10. Wrapping one particle changed the field by at most
2.05e−12. Explicit image enumeration and numerical divergence tests passed.
Revisit only if a new residual-specific field predicts energy error on separate
starts or the gradient can be reused cheaply. Freeze it before longer independent
holdouts and keep the paired-shift and timing requirements.

## Handoff to active workers

- **Claude, fcc.** Review [#16](https://github.com/jjoshua2/verifier/pull/16) and
  [#17](https://github.com/jjoshua2/verifier/pull/17) against your draft. Test
  `--heg-kernel --heg-workers 4 --chunk-size 1` only on the combined candidate in a
  new directory. Confirm AVX-512 and memory first. Time both samplers through all
  checks on the target machine. Publish actual burn, all 256 comparisons, spared
  rows, repeat, tails, R-hat, RSS and step counts. Keep accelerated evidence separate.
- **Claude, Hubbard.** The [lattice checkpoint claim](../../claims/X-verifier-lattice-resume.md)
  reports small tests. Publish the resume branch and PR with interrupted versus
  uninterrupted evidence for both samplers and rejection of changed inputs.
- **Coordinators.** The [crowded-start option](../../claims/X-verifier-heg-crowded-starts.md)
  has its own owner. Avoid a duplicate. Keep existing runs on their starting pin.
  For [Hubbard #604](../../log/2026-12-29-X-hub172-604-research-pair-Hubbard.md)
  the [archived cards](https://github.com/jjoshua2/open-problems/tree/3ff9b3c69bd51476b554f98d040b6372fc35776d/research/x-hub172-604-pair/pair-604-001)
  re-combine to 0.14850841 ± 0.00002188 per site with both tail warnings. That is
  19.77 combined SE below the listed baseline but only 2.42 below rival #37. Keep
  the rival ordering open. This is a retrospective calculation on stored 2.7.1 cards.
  Preserve both [#634 live runs](../../claims/X-sq196-06-634-hybrid-pair.md)
  and the [failed mixing screen](../../log/2026-12-29-X-spin-634-hybrid-mixing-Codex.md) as separate evidence. The 256-chain log-amplitude split R-hat of 1.0573 missed the limit of 1.05. A [separate refresh test](../../claims/X-spin-634-physical-refresh.md) is reserved.

## Other work worth revisiting

These are retrospective checks against [499c0cf1](https://github.com/jjoshua2/open-problems/tree/499c0cf100d0e41b05c3b3b196a372d846da8ed9).
All 98 source log blobs behind the [32 budget summaries](../budget/README.md)
still match the latest recorded review. The [agent instructions](../../AGENTS.md)
apply before a new study. Refresh, check reservations and compare the latest logs first.

1. **113 polarized electrons, rs 75.** Follow the [E-428 floating crystal](../../log/2026-12-25-X-floating-crystal-2d-Claude.md)
   before spending more on the [F-169 scaled fluid](../../log/2026-12-24-X-refit-113p75-muse.md).
   The crystal's own sampler reported −13492.50 ± 0.11 µHa/e, 48.50 below the
   [quoted #182 estimate](../../log/2026-12-26-X-refit-113p75-verifier-muse.md).
   Those estimates lack a matched verification. The last pair function grew too large
   at contact and random starts mixed poorly. Test the owner's proposed extrapolation
   `u2[0] = 2*u2[1] - u2[2]` on a **new copy**, save both hashes, compare ordinary,
   crowded and near-contact amplitudes, then require agreement across independent
   starts. Check kernel support for that exact form before any long pair.
2. **74-electron square, rs 50.** The [F-161 transfer](../../log/2026-12-24-X-refit-74b50-muse.md)
   [omitted the self energy](../../log/2026-12-24-X-refit-74b20-rounds-muse.md),
   accounting for about 2,559 of the apparent 2,599 µHa/e gap.
   Start from [E-417](../../log/2026-12-25-X-pair-motion-second-runs-CLAUDE.md),
   which reports −19817.2 ± 0.1 µHa/e in two accelerated runs. Compare matched
   displacement-on and displacement-off variants with the same Ewald convention
   and training budget. Verify the packaged potential first. The leftover 40 µHa/e
   is not an effect estimate. Treat [#21's older Q-04 runs](../followup/queue.csv)
   as accelerated despite the earlier label in the [log](../../log/2026-12-26-X-refit-74b50-verifier-muse.md).
3. **Retained optimization directions.** The [larger spin screens](../../research/retained-direction-large/README.md)
   lowered energy while increasing local-energy variance on both cells. In a short
   optimizer run, compare a retained direction to a reset **after** refitting the
   same global quadratic. Preserve the pyrochlore error warning. Do not screen out
   a lower energy solely because the variance rose.
