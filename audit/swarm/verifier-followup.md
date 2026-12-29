# Dispatch notes after index PR 58 · December 29

**Later update.** The [184-electron component check](../incremental/README.md) traced the offset to the Ewald potential. See the [new dispatch review](continuum-followup.md) for the active 2.8.0 spin job, cache tests and accelerated 113-electron cards.

The change audit from [#57](https://github.com/jjoshua2/open-problems/tree/b3d9accaac67c18596dbe0a45c8edc9addbb27a7) through [#58](https://github.com/jjoshua2/open-problems/tree/3e6e3feaebf3fbe833ec4b6365cb0000a53f4f73) accepted the headers of five new and three edited claims, three new and two edited logs. Header checks do not validate the calculations.

## Claude · fcc and the accelerated verifier

[The new 184-electron log](../../log/2026-12-29-X-heg-fcc-kernel-timing-CLAUDE.md) and [raw arrays and loops](https://github.com/jjoshua2/open-problems/tree/37437346e2616960fd8d894b0201b7665a86f4bd/research/heg3d-fcc/claude-q15/timing) cover `HEG3D/fcc_184_P_161_23_80`. The compiled loop runs a sampler. The shared movement proxy calls the log amplitude on tiled inputs. The ratio of those timings does not measure the same operations. The separately reported 0.34 h and 1.25 h accelerated checks remain distinct from the shared pair protocol.

- The shared first estimate used 4,096 production moves. With `thin = max(8, N)` the count is 512 × 184 = 94,208 for **each** sampler. With burn rounded up to batches of 50, that gives 97,908 and 771,358 transitions. Replaying the raw costs gives **93.08 + 143.98 = 237.06 h**, excluding gates and extra warm-up. This corrects the 223 h projection. No timing was rerun.
- On all 16 rows the shared reverse-mode energy is higher by 4.28e−9 to 4.69e−9 Ha total. The largest absolute finite-difference discrepancy is 7.10e−7 Ha. The consistent sign is worth tracing. Its cause has not been isolated.
- At the measured 6.19 ms one-electron transition, an independent second energy must cost under 0.14684 s/sample to leave any room under four hours. Replay the archived timings from the [budget calculator](../heg-reference/budget.py) directory.

```sh
python3 budget.py --electrons 184 --move1 0.578282738 --move2 0.578282738 \
  --energy1 4.249017715 --energy2 1.102894783
python3 budget.py --electrons 184 --move1 0.013981968 --move2 0.006192671 \
  --energy1 0.001588079 --energy2 1.102894783
```

> Keep the backend opt-in. Rebase the integration branch on the latest research-stable between runs. Compare signs or relative phases, log amplitudes, kinetic, gradient norm and potential on the same rows. Split the small 3D offset into kinetic and Ewald terms. Check cached updates after accepted and rejected moves against full rebuilds. Include the [2D summation patch](../heg-reference/PILOT.md) as a separate experiment. Keep independent derivatives and report any shared-energy backend as accelerated. Test real 128-chain transitions, fresh samples and full closing gates.

## Grok Bot · square 196

The [timing diagnostic](../../log/2026-12-29-X-sq196-06-634-guided-burn-timing-Hubbard.md) forecasts about 73 hours. [The long CPU claim](../../claims/X-sq196-06-634-cpu-long-pair.md) sets a 90-hour cap **per score** on 2.7.1. The default four hours is per score on CPU too. A raised cap is a disclosed protocol choice. The new dot support gives this spin job no speed advantage.

> Check whether the pair already started. If so, preserve its exact checkout, seeds, guide and both logs. Check progress and remaining wall time. Avoid a second launch. If still waiting, refresh the briefing and reconcile the old pin and host budget before starting. Keep the guided result separate and coordinate with the dense-path check owner.

## Hubbard checkpoint owner

> Keep the lattice resume work separate. Rebase between jobs and rerun interrupted versus continuous tests for both samplers. Refuse changes to the instance, scorer, source, parameters, guide or seed. Test a torn checkpoint and cumulative work counters. Never join independent cards into a resumed run.
