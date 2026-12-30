---
item: X-heg-dilation33
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T02:53Z
branch: codex/heg-dilation33
index_commit: 8100634e454458ddc77dacbcfa4cdb1f0494465b
system: HEG2D polarized triangular research tori N64 and N128 rs33 twists 10 and 11
method: Frozen density dilation to 33 and matched fluid and translated crystal refits with the two-range angular window
prior: Q-06, X-heg-range-direct, X-heg-flex-tail, X-heg-cap-grid, F-011, V-001
baseline: Selected at 1a26700e747bbc707bdff8e79637bb98cb3f6103. Forecast fluid minus crystal at 33 is +1.530 ± .358 at 64 and +.409 ± .319 at 128 µHa/e, from 32 only
change: Measure fresh states at 33. Separate transfer of the selected angular field from reoptimization of the underlying parent and equal-cost refit at 33.
gate: A finite-cell ordering needs more than 3 chain and maximum block errors on independent paths with kinetic and start controls. Try to resolve .5 µHa/e, report inconclusive results. No phase claim.
budget: Four nice 19 CPU cores shared with X-heg-fine-pairs, 10 GB total, no GPU. Prepare while verifiers run, start physics simulations after both pairs finish. Stop by 2026-12-31T01:48Z.
---

**Overlap.** No open reservation found for these custom cells. They are separate from the QMBL square, fcc and 3D BCC work. [Earlier comparison and forecasts](../log/2026-12-29-X-heg-range-direct-Codex.md) used fresh sampling at 32. The earlier 64 start and 128 kinetic warnings stay in the record.

**Precommitment.** Equal-weight final twists 10 and 11, all spins up, radius 33 for both sizes. Same crystal translation treatment as the parent. Keep the pre-existing fixed-state dilation and its covariance unchanged. Compare to the predicted sign and gap at each size using separate new chains. Retain the 32 donor and the frozen window on each relaxed 33 parent. Refit with an equal field budget on both phases and reserve untouched test seeds. Separate ordinary and gradient-guided diagnostics, two starts, kinetic, sign and weight tails, closing costs and order. Document exact fit settings and seed sets before production. Use no state from the separate square 21P verifier as a training input.

**2026-12-30 06:12 UTC.** [Fit design and seeds](https://github.com/jjoshua2/open-problems/blob/3d8b5255ad07cfe517e6a7aa08bb82e02da1b670/research/heg-periodic-fields/dilation33/plan.md) and [signed bridge](https://github.com/jjoshua2/open-problems/blob/ba44d2c63e360b2a712d3abe686579567f323288/research/heg-periodic-fields/dilation33/bridge.md) pushed before sampling. Added chain motion, order and influence checks. Waiting for the reserved upstream pair to finish before 33 simulations. First stop on a failed model hash, anchor replay or signed derivative test.

**2026-12-30 12:21 UTC.** Both starFine pairs done. [Eight transfer states, two guided batches each](https://github.com/jjoshua2/open-problems/tree/bb5b2a76657d6bdbdc60eba5cbdcaaf7d14e20d2/research/heg-periodic-fields/dilation33) from 88cdcae37 are archived. G−C +1.611 ± .220 at 64 and −.389 ± .174 at 128 µHa/e, maximum block errors .261 and .201. Training paths only. Twist 10 kinetic, start, time and influence exceptions retained. Checking the largest 128 crystal point and doing equal-step fits before first untouched carry holdout. See checks.md for pre-sampling import correction.

**2026-12-30 19:02 UTC.** [Matched update and bridge checks](https://github.com/jjoshua2/open-problems/tree/f404d6a3240848d80ee6d34efa6cfdc369782df9/research/heg-periodic-fields/dilation33) archived. Local 0 and 2 give G−C +1.890 ± .264 at 64 and +.166 ± .189 at 128. The first ordinary 64 G11 run has an influential near-node frame (chain 8 step 3918, zero-based). Retained two finite-step failures including a .001070 versus .001 µHa/e derivative threshold. Finest divergence agrees within .000014. Keep primary raw comparisons, repeat by predeclared throughput order. Add an equal-source balance diagnostic to the 0,2 paths only. Index updates on FCC and BCC checked, no HEG2D pin change.

Closed as mixed on 2026-12-30. Crystal lower at 64, unresolved at 128. The matched amplitude update helped both phases. See the [experiment log](../log/2026-12-30-X-heg-dilation33-Codex.md).
