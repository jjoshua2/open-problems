---
item: X-sc54-dense-records
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-24T11:42Z
branch: hubbard-x-sc54-dense-records-20261224
---

**Plan:** Entries for the three untouched dense 54-electron cube rows `HEG3D/sc_54_P_27_27_` 0.5, 1, 2 (listed 3.221226(2), 0.52973(10), -0.014046(8) Ha/e), outside X-dress-3d-54 (rs 15, 7.5, 4, 3). Same pipeline as X-dense-3d-14-38 and X-sc14-very-dense: smooth Slater-Jastrow-backflow + capped three-electron term of research/dress-3d (exact cusps 1/2 and 1/4, cap 2 tanh(w/2)), checkpointed damped Newton refit, started from the refitted sc_38 dense states (no published sc_54 checkpoint exists for these densities) or from the sc_54 rs 3 parent. Crowded starts (0.3 and 0.15 of the box) beside uniform starts; packaging as a JAX verifier state, logpsi-check, verifier v1.14.3 score seed 1, one process at a time. CPU only. Research only, no upstream PR.

**What would count as success, and as failure:** Success is a state more than 5 SE below the listed value on independent samples with clean crowding and R-hat, confirmed by the verifier. Failure (failed) is a resolved energy not below the listed value; inconclusive if inside error bars; unresolved if not measured.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Checkpoint (2026-12-24 07:17 EST):** status open. Branch hubbard-x-sc54-dense-records-20261224, commit efcc1ce7e14d5b6dc9570a3e2d74eed44ae300eb (pushed to fork). Starts screened: the sc_38 dense finals transferred to 54 electrons beat the sc_54 rs 3 state. rs 0.5 phase-a refit reached round 4, training samples 3221364(171) uHa/e against listed 3221226(2); still running in the background. rs 2 and rs 1 not started. No independent evaluation, crowding or verifier run yet. See log/2026-12-24-X-sc54-dense-records-Hubbard.md.

**Checkpoint (2026-12-24 08:04 EST):** status open, none of the three rows verified. Branch hubbard-x-sc54-dense-records-20261224, commit 1a74d71f9d22528dda5388f415bb1a5492fd3fd2 (pushed to fork). rs 0.5 stage 1 stopped at round 7; independent VMC 3221092(107) uHa/e, 134 below listed 3221226(2) (1.3 SE); crowded starts 0.3 and 0.15 agree with uniform within 1.2 SE; not packaged, no verifier. Stage 2 with three-electron terms: f0 gives NaN steps (excluded), default steps blew up at round 3, restarted with damped steps (RATE 0.3, CAP 0.05). rs 2 stage 1 ended at -13919(38) (training samples, listed -14046), rs 1 stage 1 at 530062(81) (listed 529730). Damped stage 2 running for all three rs in the background. See log/2026-12-24-X-sc54-dense-records-Hubbard.md.

**Checkpoint (2026-12-24 08:50 EST):** status open, none of the three rows verified. Branch hubbard-x-sc54-dense-records-20261224, commit 49f3d90e3e8ccc9956d3186a4b7c8b4788ffc7c4 (pushed to fork). Stage 2 finished; independent VMC: rs 0.5 stage-2 state 3221141(113) uHa/e, 85 below listed 3221226 (0.8 SE); rs 2 stage-2 state -13806(25), 240 above listed -14046. Extra-term runs (ps, orb, flow) and crowded-start checks running. Claude's theory states for sc_54 rs 0.5, 1, 2 copied; their energies still being measured. See log/2026-12-24-X-sc54-dense-records-Hubbard.md.

**Update (2026-12-24 08:51 EST):** extra-term runs finished round 4, training samples rs 0.5 3221023(170), rs 2 -13903(37). Branch commit eebd107d70953ad40f8c2a0bb2db3832db9e8410. Status open.

**Checkpoint (2026-12-24 09:40 EST):** status open, no verifier score yet. Branch commit 15f357b77210adb1b795d347c4be8c9bd6c4240a (pushed to fork). Claude theory states, own sampling: rs 0.5 3220632(121) uHa/e, 594 below listed 3221226 (4.9 SE), clean crowding; rs 1 529573(71), 157 below listed 529730 (2.2 SE); rs 2 -14095(40), 49 below listed -14046 (1.2 SE). Packaged, logpsi-check passes on all three; verifier waiting for another agent's score to finish. See log.

**Checkpoint (2026-12-24 10:16 EST):** status open, verifier scores pending. Branch commit c07238d417207aff27125ea523df996e704f9eb4 (pushed to fork). Claude theory states, own sampling, all runs combined: rs 0.5 3220650(66) uHa/e (8.7 SE below listed), rs 1 529602(35) (3.7 SE below), rs 2 -14130(18) (4.8 SE below). Verifier queued behind another agent's score. See log.

**Done (2026-12-25 19:45 EST):** status done. Branch hubbard-x-sc54-dense-records-20261224, commit d8a766ff605014c4d3138b2d3538b5a0cb42fa2b (pushed to fork). Short-budget v1.14.3, seed 1, 8,192 samples, all 9 physics gates pass, qualified True, status warn from sampling diagnostics only. rs 0.5 3.22028013(1185) Ha/e, 945.9 uHa/e below listed 3.221226(2), z 7.98, warnings rhat 1.0434, ess, modes. rs 1 0.52950791(663), 222.1 uHa/e below listed 0.52973(10), z 3.31, warnings rhat 1.0492, ess, thermalisation, modes. rs 2 -0.01409322(487), 47.2 uHa/e below listed -0.014046(8), z 0.96, beats_qmbl_bar false; own combined sampling was 84 uHa/e below listed (4.8 SE). No upstream PR. See log/2026-12-24-X-sc54-dense-records-Hubbard.md.
