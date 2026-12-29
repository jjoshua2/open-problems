---
item: X-heg-656-crowding
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T21:32Z
branch: bcc64-fresh-chains
index_commit: eff319314c09dfd26933f85784a6196519f7d7bf
system: HEG2D/square_113_P_113_0_75
method: Squeezed-cluster diagnostic on the frozen QMBL 656 crystal with draft verifier 28 and strict double log amplitudes
prior: X-heg-113-verification, X-heg-113-contact, verifier 28 tested different densities
baseline: Frozen 02fff144 weights 26f5951f, own mean -13491.927 microHa/e with unreliable sigma, no official result
change: Use both final position sets and the recorded log amplitudes to test a missing high-density mode. No scoring or submission changes
gate: Require agreement with the recorded amplitudes and packaged x64 including final extremes. Report hidden or borderline findings without rerolls
budget: One combined diagnostic of 128 chains for 1000 moves, up to 4000 only if borderline per c7e8c623. Stop for invalid numerics
---

The other 113-electron rounds work is at rs 20 to 40. The 57-electron transfer has separate inputs.

[Diagnostic and decision](../log/2026-12-29-X-heg-656-crowding-Codex.md).
Clear on seed 7511328, close to the low-amplitude warning threshold.
No change to #656 or the recorded uncertainty.
