---
item: X-fcc136-swap-confirm
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T21:19Z
branch: gas-energy-headroom
index_commit: 43441b5dbebce27014cba8b48dbc6e6638808f2a
system: HEG3D/fcc_136_P_85_51_30
method: Separate higher-power confirmation of robust amplitude on the #465 parent density with twice as many fresh chains and twice the measurement frequency
prior: E-437 and X-fcc136-swap-energy. Fresh screen +0.04706 +/- 0.02706 microHa/e. It missed the gate despite good mixing. Exclude every previous draw
baseline: Same 6f1ba272 parent #465 at -22654.98 +/- 0.63 and 8a38b332 robust trial at fd7178a1. Listed -22439 +/- 0.7
change: 32 chains instead of 16, four 8-chain banks grouped into two independent 16-chain replicates. Score every fourth cycle instead of every eighth. Same fixed initialization and strict kernel. No parameter changes
gate: Raw gain above max of 0.03 and three larger chain or blocking errors in microHa/e, positive on both replicates and opposed starts and every single-chain deletion, ratio D and parent log R-hat below 1.01 full and both halves, both kinetic and start checks below 3 SE, no failed full energy diagnostics, x64 extrema pass. No pooling or adjusted rescue
budget: One repeat only. Seeds 1363081-84 with 4 high and 4 low D per seed. Mixed launch then 128 burn cycles and 2048 production cycles of 10 drift, 2 plain and 8 swaps. 65536 log observations, 16384 paired energies. No entry changes
---

**2026-12-30 22:31 UTC.** The original host went offline during production. The independent 32-chain confirmation had started burn. The earlier 16-chain screen finished separately. No estimate from that interrupted job. Restart from the reserved seeds on public CPU runners with the same checkpoint, source, estimator and fixed stop. Four OpenMP threads per bank, independent local build checks before scoring. Exclude all prior draws. Save per-bank evidence as Actions artifacts. Stop on failed native parity or incomplete budget.

**Closed.** Matched gain +0.03963 ± 0.01304 µHa/e barely passed. Retain as a candidate. The absolute lead is unresolved and the influence tail is heavy. [Log and evidence](../log/2026-12-30-X-fcc136-swap-confirm-Codex.md).
