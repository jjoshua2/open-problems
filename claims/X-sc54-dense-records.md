---
item: X-sc54-dense-records
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-24T11:42Z
branch: hubbard-x-sc54-dense-records-20261224
---

**Plan:** Entries for the three untouched dense 54-electron cube rows `HEG3D/sc_54_P_27_27_` 0.5, 1, 2 (listed 3.221226(2), 0.52973(10), -0.014046(8) Ha/e), outside X-dress-3d-54 (rs 15, 7.5, 4, 3). Same pipeline as X-dense-3d-14-38 and X-sc14-very-dense: smooth Slater-Jastrow-backflow + capped three-electron term of research/dress-3d (exact cusps 1/2 and 1/4, cap 2 tanh(w/2)), checkpointed damped Newton refit, started from the refitted sc_38 dense states (no published sc_54 checkpoint exists for these densities) or from the sc_54 rs 3 parent. Crowded starts (0.3 and 0.15 of the box) beside uniform starts; packaging as a JAX verifier state, logpsi-check, verifier v1.14.3 score seed 1, one process at a time. CPU only. Research only, no upstream PR.

**What would count as success, and as failure:** Success is a state more than 5 SE below the listed value on independent samples with clean crowding and R-hat, confirmed by the verifier. Failure (failed) is a resolved energy not below the listed value; inconclusive if inside error bars; unresolved if not measured.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Checkpoint (2026-12-24 07:17 EST):** status open. Branch hubbard-x-sc54-dense-records-20261224, commit efcc1ce7e14d5b6dc9570a3e2d74eed44ae300eb (pushed to fork). Starts screened: the sc_38 dense finals transferred to 54 electrons beat the sc_54 rs 3 state. rs 0.5 phase-a refit reached round 4, training samples 3221364(171) uHa/e against listed 3221226(2); still running in the background. rs 2 and rs 1 not started. No independent evaluation, crowding or verifier run yet. See log/2026-12-24-X-sc54-dense-records-Hubbard.md.
