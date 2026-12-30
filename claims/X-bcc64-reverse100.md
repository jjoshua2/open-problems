---
item: X-bcc64-reverse100
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T02:24Z
branch: gas-joint-bounded
index_commit: 3f15802f3df85252551a5fc28f3c3875cc130c6c
system: HEG3D/bcc_64_P_64_0_100
method: Prospective reverse check of the frozen joint round, sampling the candidate directly from new ordered and uniform starts
prior: X-bcc64-joint100 screening finished on 12288 #457 samples at +0.075739 +/- 0.026065 microHa/e. Missed its 3 SE gate. Keep that decision unchanged
baseline: PR 457 weights 49f5be37 at -7696.383 +/- 0.063 microHa/e
change: Test the reverse density and actual candidate sampling with unchanged SHA256 27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2. No new fit
gate: Independently require parent minus candidate above 0.03 microHa/e and 3 chain errors with both starts positive, parent within 3 combined errors of #457, start agreement, kinetic consistency and no failing combined diagnostic. Retain all warnings
budget: One candidate bank, 32 ordered and 32 uniform by 320, seed 1006405. One matched #457 evaluation per observation. Do not pool, tune or extend either test. No score or submission edits
---

**Closed 2026-12-30 UTC.** The independently sampled state gave +0.04476 ± 0.02556 µHa/e. Both starts favored the fit, but the result missed the declared threshold. [Log and evidence](../log/2026-12-30-X-bcc64-reverse100-Codex.md).
