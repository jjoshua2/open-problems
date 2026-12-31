# Which gas ideas need a new test?

December 29, 2026 · Training and sampling audit on a Xeon 8573C with GCC 14.2.0.
The [first fix](https://github.com/jjoshua2/open-problems/pull/62) merged into
`claude/project-thread-g5l0gb` as `5e30150a`. It repaired the 2D float crystal
test. **The double build at that commit is unsafe on the tested 3D states.**
[Rounds #64](https://github.com/jjoshua2/open-problems/pull/64) merged as
`b306f836` and [FCC #65](https://github.com/jjoshua2/open-problems/pull/65)
merged as `fd7178a1` on the separate FCC training branch. Their merge trees
match the tested heads `b51bd649` and `227b728c`. The fresh BCC test uses
explicit double throughout. The
37-electron branch `bf8b163a` has the same original engine and comparison
blobs as `feb32fbd`. Use the reviewed code with the older frozen weights,
without updating a submission branch.

**December 30 follow-up.** [Four out of 14 builds](../gas-transfer/COMPILER.md)
failed on identical FCC 136 positions despite correct gradients and signs.
Claude's [GCC 13.3 probes on other positions](https://github.com/jjoshua2/open-problems/commit/bd37a6ae)
did not reproduce this failure. Use the fixed fixture and record the binary
on the actual machine. The [new strict parent check](../gas-transfer/fcc/check-parent.json)
also covers the FCC 136 kinetic terms.

## Decision queue

The [source scan](provenance.csv) checked all **178** F rows in the three
gas sections at [869879e7](https://github.com/jjoshua2/open-problems/tree/869879e7e9a7a41328384bb24c2410ca4616d060).
It searched each row and 160 distinct linked files (86 logs and 74 pinned
fork sources). None names the affected code or the tracked commit prefixes.
The [exact search terms](sources.py) are intentionally narrow. A missing
reference cannot rule out an undocumented copy. Do not change any F verdict
on that basis. The exposed decisions turn up inside *positive* experiments
and trainer notes. No original binary or original A/B sample bank was recovered.
There is no demonstrated historical rank reversal.

| Priority and evidence | Why it matters | Next controlled comparison |
|---|---|---|
| Retested · [E-436](../../log/2026-12-25-X-gas-crystals-3d-Claude.md), BCC 64 | The [fresh rs 80 screen](../bcc64/README.md) measured gains of 0.0047 ± 0.0026 for the linear global-order move and 0.1125 ± 0.0420 for the fourth round. | The [fresh reverse comparison](../bcc64/README.md#fresh-result-on-the-frozen-fourth-round) confirms a fourth-round gain of 0.1135 ± 0.0294. Check absolute tails before submission. Park the single linear step. The [frozen copy to rs 100](../gas-transfer/README.md#bcc-64) missed its gate. The [local joint fit](../gas-refit/README.md#bcc-64) and [longer pilot](../gas-order/README.md#bcc-64) left the gain unresolved. The [2,048-block test](../gas-warm/README.md#bcc-64) cleared its paired screen. The [fresh parent replication](../gas-replica/README.md#bcc-64) also passed. The [fresh direct comparison](../gas-energy/README.md#bcc-64) reached 1.63 SE with tail warnings on both states. Keep the fit for further work. Local order and the constant pull remain open. The balanced state uses the same spatial function. |
| Retested · [E-437](../../log/2026-12-25-X-rounds-fcc-liquids-CLAUDE.md) and [transfer to 0.75 polarization](../../log/2026-12-25-X-rounds-fcc-184-Claude.md) | The exact lift-law refit at rs 30 gave no gain. The 136-electron transfer missed at 152 and 184 with polarization 0.75. The copied FCC sampler shows position-dependent errors. | [Fresh strict 136 test](../gas-transfer/README.md#fcc-136) passed the parent control. The unbounded refit put 39% of training weight on one row. The [bounded fit](../gas-refit/README.md#fcc-136) fixed the new trial's compressed-pair check. No reliable gain on 1,536 fresh observations. The [robust fit](../gas-order/README.md#fcc-136) stabilized training but one chain reversed the fresh comparison when omitted. [Mixed warm-up](../gas-warm/README.md#fcc-136) prevented low launches in the matched 136 test. Check [spin and ratio mixing](../gas-replica/README.md#fcc-136) even when the energy settles. [Energy confirmation](../gas-energy/README.md#fcc-136) passed the paired gate narrowly. Check the reverse density and influence tails next. The unchanged 0.75 transfer remains separate. A density jump is a different test. The [184-electron capped pair](../trained-gas/README.md#production-status) finished on earlier code. |
| 2 · [E-426](../../log/2026-12-25-X-iterated-backflow-polarized-Claude.md), [E-427](../../log/2026-12-25-X-rounds-liquid-37-CLAUDE.md) | The old 21-electron comparison favored second-order motion over 36 extra steps by 11.3 ± 3.3. The old float error depends on the state. On 37, even the patched float path lost precision. | Check [21](../../claims/X-rounds-liquid-21.md) and [37](../../claims/X-rounds-37-double.md) for active work first. Repeat that equal-step comparison with both arms trained and compared in strict double. Validate rs 10 on 37 before carrying further. A failed kinetic check or tail warning still needs its own diagnosis. |
| 3 · [26-electron notes](https://github.com/jjoshua2/open-problems/blob/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds/README.md) | The fine-grid extension was dropped after nine steps and spin-force variants after linear forecasts. No matching archived weights in the six-state tree. | Recover weights and optimizer history first. Recompute scores and response gradients before extending the fit. Keep the longer-training confound and the separate pair-motion forecasts out of the rounds comparison. |
| Keep separate · [E-428](../../log/2026-12-25-X-floating-crystal-2d-Claude.md) | The 57/113 warm-up issue and runaway contact have separate evidence. Only 69 survives in that tree. | Preserve both starts and the [contact control](README.md). Do not attribute settling to the float change. |

F-169 and F-214 concern capped states. F-178 and F-179 use different BCC trial
functions. F-211 concerns the pair-motion engine. The [Muse rounds attempt](../../log/2026-12-25-X-refit-21p30-rounds-verifier-muse.md)
stopped before training. These are poor candidates for a float-driven replay.
The FCC spin trainer, the plain Q-15 state, and the compiled kernels of
[verifier PR 14](https://github.com/jjoshua2/verifier/pull/14) are separate
implementations. A failure here does not diagnose Claude's current pair.

## How to act on a mismatch

1. Recover the exact source, compiler, flags, weights and binary. Restart the worker
   in a clean checkout. Save deterministic probes including typical and crowded rows.
2. Compare the **sampling** log amplitudes, their differences, signs, gradients and
   local kinetic energy against packaged JAX x64 on the same positions. A constant
   log offset can cancel. A position-dependent offset changes Metropolis ratios.
3. If sampling agrees and only energies differ, rescore the saved positions with a
   validated build. Repeat any training or selection driven by the bad energies.
   If relative amplitudes differ, start new chains and recheck acceptance and mixing.
   A score made independently from a frozen state stays separate from its training.
4. Compare matched-cost variants with independent evaluation data. Record an
   unresolved result when the control is missing. Do not promote a sensitivity
   probe, a repaired build or an old point estimate to a score.

## What failed on this machine

[Archived rounds probes](rounds.json) and [FCC probes](spin.json) cover 18
checkpoints and 464 configurations. Identical positions were used for every
precision within a row. These are short numerical tests, without an equilibrium
assumption. Energies below are µHa per electron. They measure implementation
error on individual inputs, not a correction to subtract from an old mean.

| Probe | Observation | Interpretation |
|---|---|---|
| 2D crystal 69, 113 | Old float vs double maxima 826.52 and 757.50. After #62, 0.000065 and 0.000029. | All 64 old errors exceeded 1 even after the median-based fallback in `compare.py`. Signs and gradients could agree. |
| Liquid 21, rs 5 | Old float missed JAX kinetic energy by 34,885 on the first row. A 1% last-pair-function change shifted the float error by up to 245 on fixed positions. | A shared bias need not cancel. This perturbation is a numerical sensitivity test only. |
| Liquid 37, four densities | After #62, 19 of 128 positions still differed by more than 1. At rs 10 on row 7 the patched float error against JAX was −1,084.68, conservative double +0.000005. | Default to double when the second-order term is present. The median filter missed all 19. |
| BCC 64, polarized rs 80 and balanced rs 100 | On four JAX checks the original double kinetic errors were +1,619 to +2,745. Conservative double was within 0.000001. The polarized log errors were +86.94 and +83.73. | Both old precision modes could agree on the wrong log amplitude. Recheck the sampler itself. |
| FCC 136 rs 30 and 181 rs 50 | Across 16 positions each, the range of old minus JAX log amplitudes was 54.07 and 203.39 for **both** old builds. The strict float ranges were below 0.000000002. | Validate the separately copied FCC engine before using even its double sampler. |

[Independent derivatives](jax.json) use JAX 0.8.3 in x64 on the first
position and the position with the largest post-#62 discrepancy in each
selected batch. [FCC amplitude check](fcc.json) uses the entire saved probe
set for two representative states. The initial BCC check stopped on the first
log mismatch. Repeating the identical inputs while recording all deviations
exposed the double error. In the raw data `old` is the original float build,
`strict` is the changed float build, `double` is the original double and
`strict_double` uses conservative double. `energy` in the two scan files is
a discrepancy **against original double**. For 3D use the independent checks
to judge which side failed. The FCC outlier mask is a counterfactual, not
evidence that a particular historical command used it.

At the pinned source, `train.py` uses float local energies in optimizer steps,
and `gain.py`, `scope.py`, `worth.py` and `freeze.py` also use default energies.
`compare.py` rechecks only rows beyond eight median absolute deviations.
`own.py`, `starts.py` and `score.py` use double. The old `carry.py` prints a
float diagnostic after building the parameters. The rebuilt 113 crystal was
never fitted using that diagnostic.

## Follow-up regression checks

The [rounds change](https://github.com/jjoshua2/open-problems/tree/b51bd649a1879e9f7c0f49eeda44c6b1ee6d6ce4/qmbl-gas-rounds)
made three tests pass, including the new BCC regression which failed on the
merged #62 engine. The 69 and 113 controls still agree within 0.000063 µHa/e
on their original inputs. An identical-state comparison returned zero difference.
The new default uses double on nonempty `P2` and for every `compare.py` row.

The [rounds-spin change](https://github.com/jjoshua2/open-problems/tree/227b728cdfbfc8f9cbdba02d446fb4b42fae0b96/qmbl-gas-rounds-spin)
checked the two precision modes on four **additional** positions each at 136
and 181 electrons. Max log error vs packaged JAX was below 1e−10, max drift
gradient error below 4e−11. No FCC kinetic certification follows from that check.
All 18 saved checkpoint files are unchanged.

## Replay

Run the following from a clean directory with `OP` pointing at the fork's git
repository, `INDEX` the index, `DATA` the QMBL data directory and the research
Python environment active. The scans require GCC, JAX x64 and OpenMP. Run
each command in a new process. Changes of compiler or CPU can change results.
The liquid input hash check deliberately stops when a trajectory differs.

```sh
set -eu
A="$INDEX/audit/heg113"
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
for item in old:feb32fbdaeeee386b8d81034cb35e77aefdba446 patched:5e30150a1e2d5e2a35c84d0660efa7978c3045c0 liquid:bf8b163afcc166b5eb3a80e7c7da607c69075808 spin:1a1f38acc8245391f596846b54837c1aa077b67d
do
  dir=${item%:*}
  path=qmbl-gas-rounds
  if [ "$dir" = spin ]; then path=qmbl-gas-rounds-spin; fi
  mkdir "$dir"
  git -C "$OP" archive "${item#*:}:$path" | tar -C "$dir" -x
done
cp -r old reference
sed -i 's/-O3 -march=native -ffast-math /-O2 -march=native -fno-strict-aliasing -fno-math-errno /' reference/train/engine.py
cp -r spin spin-fixed
sed -i 's/-ffast-math /-fno-math-errno -fno-strict-aliasing /' spin-fixed/train/engine.py
python "$A/precision.py" old patched "$DATA" old/states liquid/states "$A" > rounds.json
python "$A/identify.py" old patched reference "$DATA" rounds.json \
  old/states/HEG3D/bcc_64_P_64_0_80/params.npz old/states/HEG3D/bcc_64_P_32_32_100/params.npz \
  liquid/states/HEG2D/square_37_P_37_0_10/params.npz old/states/HEG2D/square_21_P_21_0_5/params.npz > jax.json
export OMP_NUM_THREADS=1
python "$A/precision.py" spin spin-fixed "$DATA" spin/states > spin.json
python "$A/fcc_check.py" spin spin-fixed "$DATA" spin.json > fcc.json
```

For the [failure trace](sources.py), fetch the listed source commits in the index
checkout. The script reads pinned git objects, including the historical log tree.
It makes no changes to the failure table.
