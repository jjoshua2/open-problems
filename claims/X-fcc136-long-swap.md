---
item: X-fcc136-long-swap
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T18:33Z
branch: gas-parent-exchange
index_commit: d048b8d030a70b3ee7f5f1b4925d5179e66abc20
system: HEG3D/fcc_136_P_85_51_30
method: Independent long signed-ratio confirmation on frozen #465. Stress opposed spin patterns at launch. Logs only, distinct from parent energy rechecks
prior: X-fcc136-exchange (2.03x bulk per second but ratio R-hat 1.036), X-fcc136-hamiltonian (both schedules near 1.016 at 320 cycles)
baseline: Frozen parent 6f1ba272 and robust trial 8a38b332 with strict fd7178a1. Keep baseline drift plus swaps. No ranking of candidate energies
change: After the mixed launch permute positions to high or low local spin order D only at initialization. Burn 128 further cycles, then collect 2048 cycles at ten drift, two plain and eight symmetric swaps per cycle. No thinning, early stopping or adaptation
gate: Require ratio, parent log and D R-hat below 1.01 both full and in each time half. Opposed starts must differ at initialization, agree in production within three independent start SE for all three means, and no low launches at production, invalid signs or failed x64 checks. Report all warnings including low number of chains
budget: Seed 1363063. Eight independent fresh starts (4 high, 4 low), 512 attempts to change D per start before the fixed burn, 16384 production draws. No verification, training or entry changes
---

**Closed 2026-12-30 UTC.** All full and half ratio, log and D diagnostics passed on eight long chains. Energy and tail checks need new data. [Log and evidence](../log/2026-12-30-X-fcc136-long-swap-Codex.md).
