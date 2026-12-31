---
item: X-heg-twist33
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 2.16
gain: none
date: 2026-12-31
index_commit: 1cdea1a63b9df908e557a0cdbb29fbded563ee7f
system: HEG2D polarized triangular research tori N64 and N128 rs33 twists 10 and 11
method: Crystal twist response by a two-sided signed bridge and a 64-cell point group check
prior: X-heg-dilation33, X-heg-guide31, X-heg-cap-grid, F-011, V-008, Q-06
baseline: Frozen Local 19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4. Direct C twist 11−10 +.306 ± .288 at 64 and +.233 ± .223 at 128. Raw gap change at 128 +.824 ± .329 µHa/e.
control: Signed sector swap, own diagonal energies, guide weights and exchange counts passed. 64 rotation passed for both fitted states. Five influential points retained after derivative checks.
comparison: C11−C10 +.089 ± .155 at 64 and −.027 ± .046 at 128 µHa/e. The latter clears neither three errors nor the ±.10 equivalence criterion. Fluid response +1.058 ± .241 at 128, combined change in gap +1.085 ± .246.
retry: Independent batches at 128, at least twice this effective count if the true crystal response vanishes. Test another shape before interpreting melting. The free shell is a poor correction for this fluid.
outcome: inconclusive
evidence: reweighted
evaluator: Double signed crystal guide mixture at 43fe838d61fa0896671573035a0d26b70a211ee1 with new symmetry and twist checks. Custom research tori.
artifacts: https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist.md
branch: codex/heg-dilation33
commit: b8109250b5fbce35f86f4b3fb4cd4eef188d7722
pr: none
---

**Question.** How much of the boundary response is in the floating crystal? [Protocol](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist-plan.md), [commands](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist.md#reproduce), [checksums](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist.sha256). CPU 16,18,20,26 nice 19 in float64, launch index 487e46b46f90f8beb457707562aec8f4a624d0f8. Reuse the two original guided Local trials. HMC plus ordinary proposal, 4096 burn, every other retained step in each of 12 chains after reconstructing all translation choices. Each row below uses 24576 per source. The ordered seeds are 11, 10. Add 300000 to each for translation. No cross-twist kinetic null. Peak RSS 368140 KiB, elapsed 2228 s.

| Cell and job | Seeds | Requested / completed | 11−10 µHa/e | Checks and cautions | Card |
|---|---|---:|---:|---|---|
| 64 and 128 controls | deterministic group, shell, Local r0 at 64 | 12 operations per size | free determinant 0 and −15.014 | 64 mapped both states on 24 points each, 128 no matching symmetry | [controls](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/data/twistControls.json) |
| 64 r0 | 93100011, 93100010 | 49152 / 49152 | −.185 ± .246 | 373 s, influence .210 | [r0](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/data/twist64r0.json) |
| 64 r1 | 93101011, 93101010 | 49152 / 49152 | +.362 ± .187 | 334 s, influences .157 and .141 | [r1](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/data/twist64r1.json) |
| 128 r0 | 93100111, 93100110 | 49152 / 49152 | −.027 ± .071 | 742 s, influence .242 | [r0](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/data/twist128r0.json) |
| 128 r1 | 93101111, 93101110 | 49152 / 49152 | −.026 ± .059 | 775 s, influence .261 | [r1](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/data/twist128r1.json) |

**Decision.** [Pooled C](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/data/twist.json) uses separate normalization solves through each deletion. At 128 the three-error interval [−.165,.112] leaves the planned small-response claim unresolved. The five large influences passed at .001 to within .00078 µHa/e. Retain the 64 sign discrepancy between repetitions. [Combining with the independent fluid](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/data/twistGap.json), the change in the 128 gap exceeds four chain and matched block errors. Maximum block SE .257 with common durations 8 to 2048 cycles. The free determinant twist change has opposite sign to the 128 interacting fluid. No new absolute samples, phase claim, submission or superseded score.
