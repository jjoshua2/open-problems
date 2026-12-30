---
item: X-bcc64-parent100
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T18:00Z
branch: gas-parent-exchange
index_commit: a60fb7218c79b75555e86f92647f3251e05ba122
system: HEG3D/bcc_64_P_64_0_100
method: Independent replication from the original #457 parent density, with two fresh banks and no retraining. Measure the frozen joint state on the same positions
prior: E-436, X-bcc64-joint100, X-bcc64-reverse100, X-bcc64-long100 (+0.08361 +/- 0.02441 microHa/e on the joint density)
baseline: Parent 49f5be37 at -7696.383 +/- 0.063 microHa/e and joint 27afc17d, strict b306f836 with new host probes
change: Switch the sampling density back to the parent and increase chain count. Use original launch schedule. Raw gain primary. Fixed signed correction calibrated only on the spent 1006404 parent sample, diagnostic only
gate: Independent lead if raw parent minus joint exceeds 0.03 microHa/e and three times the larger chain and blocking error, both seeds and start groups positive, order and signed ratio R-hat below 1.01, parent and kinetic checks within 3 errors and no direct diagnostic failure. Report tails, deletions and compatibility with the old estimate. No adjusted rescue
budget: Seeds 1006431 and 1006432. Each 16 jittered plus 16 uniform by 2048 blocks of 4 drift + 4 plain, measuring every fourth block. 32768 matched positions total, no old samples in the estimate. Fixed stop, no entry edits
---

**Closed 2026-12-30 UTC.** Raw paired gain replicated on the parent at +0.07050 ± 0.01839 µHa/e. Absolute lead over #457 unresolved. Parent tails warn. [Log and evidence](../log/2026-12-30-X-bcc64-parent100-Codex.md).
