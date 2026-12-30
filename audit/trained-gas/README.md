# Trained gas states and the four-hour target

**December 30, 2026 UTC.** Use the [pinned verifier](../../VERIFICATION.md) for scores. The
[experiments](https://github.com/jjoshua2/verifier/pull/15) are merged in the verifier fork.
[Claude's CPU kernels](https://github.com/jjoshua2/verifier/pull/14) now include
[faster proposals and tighter checks](https://github.com/jjoshua2/verifier/pull/16),
[parallel packaged checks](https://github.com/jjoshua2/verifier/pull/17) and
[selected proposals](https://github.com/jjoshua2/verifier/pull/20). The
[2.10.0 bundle](../../VERIFICATION.md#what-changed-in-2100) includes these
kernels and [crowded-start checks](https://github.com/jjoshua2/verifier/pull/28).
This study produces **no verified pair**.

## Production status

[Claude's log](../../log/2026-12-29-X-heg-fast-kernel-option-CLAUDE.md)
reports two full **26-electron 2D** accelerated pairs. All four runs warn on
R-hat, three on tails, one on modes.

**The first full 184-electron pair passed as accelerated.** The
[December 30 log](../../log/2026-12-29-X-heg-fast-kernel-option-CLAUDE.md)
updates the earlier [#14 table](https://github.com/jjoshua2/verifier/pull/14).
Both runs used revision `000addfe`, 128 chains and 65,536 observations
per sampler on `HEG3D/fcc_184_P_161_23_80`. Both warned on R-hat and modes.

| Sampler | Seed | µHa/e | Sampling hours | Closing hours on shared cores |
|---|---:|---:|---:|---:|
| First | 4101 | −9425.02 ± 0.13 | 2.2 | ~2.5 |
| Second | 4102 | −9425.02 ± 0.13 | 4.6 | ~2.5 |

Combined **−9425.02 ± 0.09**, about 1.3 combined errors from the older
−9424.85 ± 0.09. The reported stages add to about **11.8 hours**.
Concurrent wall time was not given. The second sampler alone took
4.6 hours before closing. The newer kernel and parallel closing changes
need a timed pair together. Short-window speedups cannot establish that
the pair fits four hours. At a hypothetical 2.4× on sampling and 3.8×
on closing, the sequential sum is still 4.15 h before startup.

The [188-electron rs 100 result](../../log/2026-12-30-X-q15-spin-settling-CLAUDE.md)
is a different state. Keep its timing separate. The [original 184 entry #645](https://github.com/quantum-many-body-leaderboard/open-problems/pull/645)
is already in review. Its [timing audit](../../log/2026-12-30-X-heg184-entry645-Codex.md)
finds 1.59 h of sampling and an additional 1,175 s of closing checks,
1.91 h in reported stages with 32 kinetic samples per run. To establish
the four-hour target, log both cards, actual sampler and kinetic method,
all 256 closing checks per run, warnings and total elapsed time including
startup and closing checks. A shared forward Laplacian with independent
packaged checks gives accelerated evidence. Read `mode`, `verified` and
`claim_ready` even after a pass. Check both crowded-start verdicts on
2.10.0 jobs. Keep the original cards of earlier jobs intact.

**Closing memory.** [Merged #31](https://github.com/jjoshua2/verifier/pull/31)
at `02ff2c1d` preserved all complex log values and their order on the
[184-electron split test](../gas-replica/closing.json). With 512 MiB of
simulated free memory, XLA's 4,096-row scratch plus output estimate of
10.38 GiB fell to 166 MiB per 64-row call. The odd-length case passed too.
Only 16 distinct archived positions were used. Peak RSS was 582 MiB.
[Reproduce](../gas-replica/REPLAY.md#packaged-closing-memory) before
extrapolating to a different state. The [current research pin](../../VERIFICATION.md#closing-memory-on-cpu)
includes #31. The fixture used the earlier draft commit.

At `3f0ce291` we ran 33 targeted planning, fallback and labeling tests
and checked the actual frozen 113 crystal. Both kernels refused it. The
[3D rounds training issue](../heg113/PRECISION.md) concerns a different
implementation from the capped FCC kernel.

## Selected electron proposals

The [merged draft tree](https://github.com/jjoshua2/verifier/tree/ac5f9dfc01a4da53007a0ee26512ba9f17aebae1)
matches the tested files. [Verifier PR 21](https://github.com/jjoshua2/verifier/pull/21)
reconciles that draft with research-stable 2.9.1. The timings here use the earlier
`ac5f9dfc` tree. Keep each active pair frozen on its starting revision.

The kernel in the earlier timing run generates the three selected
coordinates of a single electron using the original flattened JAX indices. The first
use of each new window shape compares against the dense draw. A changed bit stops
the run. Six focused draw tests passed, including a deliberate fault. Twelve more
kernel safety and labeling tests passed on the combined #16 and #17 tree.

On the [trained 184-electron benchmark](proposals.json), **89,856** single-electron
proposals agreed byte for byte. Final positions, acceptance counts, signs and log
amplitudes matched, as did the energy components after the long windows. Median
draw time fell from 54.85 to 9.56 ms per 50 steps and 226.14 to 30.44 ms per 184.
At the earlier burn length this saves about **12 minutes of draw time** per pair.
The all-electron sampler still draws every displacement.

With prior four-worker replay timings, this run projected 5.17 h for dense and
5.32 h for selected draws, including the same 1.71 h closing allowance. Kernel
time varied enough to swamp the draw improvement. This comparison does not
establish an end-to-end gain. Do not subtract these estimates from older runs
on a differently loaded host to claim a speedup.

[Eight-worker timings](workers62.json) on 16 archived positions reduced projected
replay from 0.854 to 0.416 hours per score. The worst absolute differences
against stored kinetic terms were 2.34e−15 Ha for reverse AD and 7.15e−7 Ha for
finite differences. Peak process RSS was 837,208 KiB. The earlier four-worker
trial used eight rows on the same machine under different load, so these
estimates are planning inputs. No gate was scored.

| Projected hours with eight replay workers | All electrons | Single electron | Sequential total |
|---|---:|---:|---:|
| Dense draws, archived starts | 1.41 | 2.89 | 4.30 |
| Selected draws, archived starts | 1.41 | 3.03 | 4.44 |
| Selected, first 16 uniform windows for warm-up | 1.38 | 2.12 | 3.50 |

The [uniform run](adaptive62.json) reproduced the original seed 301004 steps
and acceptance fractions in every tuning window in both samplers. It took
7.27 ms per single-electron move on average after the first window. Substituting
this short timing into a long budget is a sensitivity test. Machine load changed
during these probes. The window estimates are not confidence limits.

### Longer timing check

[Longer run](sustained.json), same seed, same 128 chains. All first 16 step
sizes and acceptance fractions were reproduced for both samplers. We timed
128 tuning windows for individual moves and 32 for all electrons, then eight
184-step windows per sampler with all 128 local energies each. These timings
cover only a fraction of the required warm-up. No energies from these short
chains are used as score evidence.

| Sampler | Later warm-up ms/move | 184 moves plus energies, s | Hours using earlier burn counts |
|---|---:|---:|---:|
| All electrons | 19.05 | 4.08 | 1.08 |
| One electron | 7.33 | 1.79 | 2.06 |

The sequential subtotal is **3.14 h** with earlier counts. Substituting
the last observed step in each burn formula gives 13,050 and
677,150 moves and **3.14 h**. The calculation counts the observed
windows once. For the rest it uses mean tuning cost after window 16 and mean
sampling cost after the first 184-step window. It includes the eight-worker
packaged replays with one cold singleton per method per score. It still omits
kernel build, initial log amplitude and energy comparisons, other gates, extra
burn and persistence. The longer and shorter probes ran under different CPU
load. A full timed pair on this host is the remaining test.


At the selected, archived-start costs the individual burn moves, measured across 128
chains, need to average less than **9.74 ms**, or **7.08 ms** leaving 30 minutes
for remaining work. The direct measurement was 12.10 ms. Time this first on
the target host. Report the complete pair before saying it fits.

For the [closing probe](closing_probe.py), set `V` to the tested draft checkout,
`A` to this directory and `d` to the extracted archive described in the
[verifier benchmark instructions](https://github.com/jjoshua2/verifier/blob/321b7824b84cfdfebc151a70cb23f193d0a0f9c5/experiments/heg_replay/README.md).

```sh
export PYTHONPATH="$V:$V/experiments/heg_replay" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export JAX_ENABLE_X64=true JAX_PLATFORMS=cpu OMP_WAIT_POLICY=passive
OMP_NUM_THREADS=1 python "$A/closing_probe.py" "$d" 8 > workers62.json
OMP_NUM_THREADS=8 python "$V/experiments/heg_replay/proposal_bench.py" "$d" > proposals.json
OMP_NUM_THREADS=8 python "$V/experiments/heg_replay/adaptive_bench.py" "$d" > adaptive62.json
OMP_NUM_THREADS=8 python "$A/sustained.py" "$d" > sustained.json
```

Run `python audit/trained-gas/proposal_budget.py` from the index. For new inputs,
use the [probe](https://github.com/jjoshua2/verifier/blob/321b7824b84cfdfebc151a70cb23f193d0a0f9c5/experiments/heg_replay/proposal_bench.py)
on the same archive as the earlier trials. Eight OpenMP threads, one BLAS thread,
JAX 0.8.3 x64 CPU, three alternating repetitions, seeds 4101–4103. The short estimate
sums median measured windows, the same 13,350 and 677,150 burn counts and 512
production windows per sampler, 128 chains, 184 steps each, 65,536 energies and
both packaged checks on 256 rows per score. It omits compilation, initial comparisons,
other gates, logging and any additional burn. CPU hours divided by 3.5 give a
necessary average CPU throughput at those costs with 30 minutes reserved. It is
an ideal scaling calculation. Use measured wall time for a launch decision.

## Can 184 electrons fit?

### Earlier timing baseline

For `HEG3D/fcc_184_P_161_23_80` the answer depends on which calculation needs to fit.
The launcher cap is per score. Budget for the entire pair and for checks after sampling.
**A four-hour pair has not been demonstrated.** The earlier estimates below
used up to four replay workers. See [the new probes](#selected-electron-proposals)
for eight workers and variability across starts.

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

**Previous performance target.** With four replay workers the local energies and closing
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

- **Claude, fcc.** Keep ongoing jobs on their original SHA. For a new diagnostic
  freeze the reviewed draft tip, record its SHA and run the timing checks first. Test
  auto selection at `3f0ce291` and the `--plain` control in separate directories.
  Use `--chunk-size 1` where needed for memory in each
  new directory. Confirm AVX-512 and memory first. Time both samplers through all
  checks on the target machine. Publish actual burn, all 256 comparisons, spared
  rows, repeat, tails, R-hat, RSS and step counts. Keep accelerated evidence separate.
- **Claude, Hubbard.** [Draft PR 22](https://github.com/jjoshua2/verifier/pull/22)
  is separate from HEG. Test the interruption cases after integrating any
  overlapping pair or scorer changes. Keep existing runs pinned.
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

1. **113 polarized electrons, rs 75.** The [new transfer](../heg113/README.md) repairs
   the last contact on a frozen 69→113 transfer. Prioritize kinetic consistency
   and the full independent pair over further tuning of the scaled fluid. Keep
   [E-428](../../log/2026-12-25-X-floating-crystal-2d-Claude.md) separate.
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
