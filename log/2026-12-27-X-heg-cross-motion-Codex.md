---
item: X-heg-cross-motion
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: 106
gain: 0.224 +/- 0.009 and 0.324 +/- 0.021 microhartree per electron over Cross, fluid and crystal, paired HMC
date: 2026-12-27
system: 2D HEG triangular polarized N64 and N128 rs30 to 33 final twists 10 and 11
outcome: mixed
evidence: own sampling
branch: codex/heg-cross-motion
commit: c8b932d92262c04d91c1c047c6580482bd360de4
pr: none
index_commit: bcfb1169c710fdea7976f618fd6c3eb97f130a92
method: Cross motion and amplitude updates with a signed two-sided bridge
prior: Q-06, X-heg-guide31
baseline: Frozen Cross at 988dbc1d6747db8c4893ab3509b3b32319b6e96c
control: Cross gap −.483 ± .078 and independent guide −.466 ± .159 µHa/e
comparison: Joint over scalar-only steps .079 ± .009 and .176 ± .020 µHa/e. Fourier transfer lost on all seven targets
retry: Fresh direct Flex repetitions and longer kinetic tests as in X-heg-flex-tail
evaluator: Native float64 HEG research routines at c8b932d92262c04d91c1c047c6580482bd360de4
artifacts: https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/replay.md
---

[Research note](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/README.md) · [Reproduce](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/replay.md) · [Preregistered primary](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/plan.md) · [Density panel](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/data/panelR0R1.md) · [Balance](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/kinetic-results.md) · [Previous Cross fit](2026-12-26-X-heg-guide31-Codex.md)

**What is lower.** The fixed Cross fluid at 128/31 gave −30956.606 ± .057 versus the translation-projected crystal −30956.123 ± .053 µHa/e on 2,359,296 fresh draws. Fluid minus crystal −.483 ± .078 (largest block SE .080), twists −.539 ± .112 and −.427 ± .108. Bounded shifts −.496 ± .079. The independent guided repeat gave −.466 ± .159 with different chains and the same evaluator. Raw kinetic balance has heavy tails. The [independent Torch checks](../library/code/triangular-cross-oracle.md) cover fixed configurations.

[Joint motion and scalar changes](../library/code/pinned-motion-probes.md) shifted all 86 well-conditioned pinned exchange paths. X0–2 trained, X3 and X4 tested against two independent new HMC batches. [Paired](../library/code/cross-three-state-bridge.md) gains exceeded the separately optimized scalar steps by .079 ± .009 and .176 ± .020. Changes over the scalar include compensation. [New direct gap](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/data/gap128r31A0A1.json) −.502 ± .284. Smaller paired errors cannot establish a new absolute energy difference. [Separate Langevin bridges](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/three.md) on X5 and A2 confirmed both savings at .247 ± .016 and .267 ± .029, independent of both HMC pairs. Both signs held at both twists. Direct A2 gap +.271 ± .522, direct A0–2 gap −.244 ± .257. A [covariance calculation](../library/code/matched-bridge-deletions.md) on the shared chains gave −.383 ± .105 with block envelope .120. This last calculation uses weights chosen after HMC. The MALA bridge flagged kinetic balance at twist 11 in the fluid and a kinetic time split at 10 in the crystal.

**Negative transfer.** With an [equally budgeted additional fit](../library/code/matched-fourier-refits.md), bounded gaps at 64 for 30 through 33 were −.941, +1.437, +3.242 and +5.410. At 128 they were −2.344, −.149, +1.868 and +3.595. The 128/31 contrast has SE .145 and is inconclusive. The [ordinary 64/30 shift failure](../library/code/crystal-outlier-replay.md) remains. The fresh R2 Langevin repeat at 64/30 gave −1.049 ± .303 bounded. [Forecasts](../library/code/phase-gap-forecast.md) for four interior cells fit several laws under [bounded weights](../library/code/phase-forecast-residuals.md). Linear interpolation of the gap times squared density radius gives a crossing shift of +.673 ± .093 between sizes. The frozen 128/31 Fourier increment lost on all seven targets in both phases. [Reversing it](../library/code/transfer-step-test.md) or shrinking to one quarter also lost on average. Signed changes use the same Refit draws. [Triplet order](../library/code/triangular-triplet-pool.md) survives size doubling much more strongly in the crystal. No third phase established.

**Failures and controls.** The original direct and gradient-guided energy mismatch did not repeat on Cross. [Partitioning the pole](../library/code/cross-kinetic-controls.md) gives holdout balance +.51 ± 1.83. At 128/31 Refit a [second direct proposal](../library/code/refit-tail-mobility.md) gave 37 high-gradient entries in 196,608 draws against five in 393,216. Energy changed −.089 ± .196. At 64/31 the repeat on [separate Mobile chains](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/data/mobile64r31b2_3x4096.json) missed its two-error threshold, −108 ± 51 parts per million relative to the original guide, despite 37 entries. Mobile minus guide energy −.638 ± .277. Sparse visits and time splits remain warnings. [Projected crystal guidance](../library/code/cross-crystal-guide.md) leaves center-of-mass energy −.031 ± .016. The [translation-gain check](../library/code/translation-gain-tests.md) corrects the [frozen scaling statement](../library/formulas/scaled-coordinate-rs-transfer.md). The potential commutes with translation and can still change its mean after projection. An exact ring example gives 1/34. The 2D data are compatible with a small potential contrast.

A [split by proposal scale](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/data/stepPool.json) gave small minus large signed gain +.011 ± .033 in the fluid, −.122 ± .058 in the crystal. A larger repeat should retain both scales. [Independent tail jobs](../library/code/fresh-nodal-tail-pairs.md) are ready. Only short implementation checks have run on that new launcher.

**Execution.** Own sampling only. Budget approximately 106 allocated core-hours across these custom cells at four low-priority CPU threads, one BLAS thread, float64 and no GPU. [Commands and seed conventions](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/replay.md), [sample settings](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/direct.py) and [raw jobs](https://github.com/jjoshua2/open-problems/tree/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/data) include the extra measurements and failed checks. The cost estimate uses elapsed time and excludes the 3D entry and Gamma test logged separately.

**Next.** On independent 128/31 chains with the Flex nodes, use both the guide and mobile sampler to shrink the absolute uncertainty. Test the N-01 BCC54 projected scaling with paired potential means. Test local force information on the new size before transporting a step. These are custom research cells. No leaderboard entry is replaced.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown.
