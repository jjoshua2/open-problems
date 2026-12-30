---
item: X-bcc64-long100
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T03:28Z
branch: gas-warm-control
index_commit: 8b4ff5fea6ba7b841edcaf27527d57cddd085729
system: HEG3D/bcc_64_P_64_0_100
method: Double the prior trajectory length on new direct chains for the joint state, raise chains per start to 16, compare raw and fixed zero-mean Hermiticity control
prior: E-436, X-bcc64-joint100, X-bcc64-reverse100, X-bcc64-order100. Order IAT 7.48 and raw gain +0.037 +/- 0.035 on the last diagnostic
baseline: PR 457 parent 49f5be37 at -7696.383 +/- 0.063 microHa/e and frozen joint 27afc17d with strict rounds b306f836
change: 2048 blocks per chain, drift then plain, same warm-up and energy spacing as the 1024 pilot. Fixed control fitted only on that spent pilot. No pooling
gate: Lead requires raw gain over 0.03 microHa/e and three times the larger of blocking and chain errors, both starts positive, R-hat below 1.01 on order, kinetic checks and parent and starts within 3 combined errors, no diagnostic failures. Adjustments cannot rescue misses
budget: Seed 1006421, 16 ordered and 16 uniform by 2048 blocks with order each block and both energies every fourth. 16384 matched positions. Diagnostic budget below the projected precision run. No extensions, score or entry edits
---

**Closed 2026-12-30 UTC.** Raw matched gain +0.0836 ± 0.0244 µHa/e. Both starts positive. Replicate from the parent before promoting. [Log and evidence](../log/2026-12-30-X-bcc64-long100-Codex.md).
