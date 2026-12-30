---
item: X-fcc136-hamiltonian
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T18:13Z
branch: gas-parent-exchange
index_commit: d36d93ec2aa2e0b6e5e64df8b80a04bb5a03a61c
system: HEG3D/fcc_136_P_85_51_30
method: Matched signed ratio mixing on fresh starts. Replace 10 drift steps by one exact Metropolis-corrected Hamiltonian trajectory. Diagnostic only, separate from Claude's parent energy checks
prior: E-437, X-fcc136-exchange, X-fcc136-mixedcheck. No energy comparison
baseline: Parent #465 6f1ba272 with frozen robust 8a38b332, fd7178a1. Same mixed launch, then ten drift, two plain and eight swap proposals
change: Ten reversible leapfrog steps with refreshed Gaussian momenta and random scale, same plain and exchange steps. Set width once on spent exchange positions by accepted mean squared displacement among scales 1.1, 1.8, 2.6, 3.4 with expected acceptance at least 0.4, else smallest
gate: Useful if ratio bulk ESS per second exceeds control by 1.5x, split R-hat improves, balanced signed ratio, parent log and D within three paired-start SE, steps reversible, finite signs and packaged log checks. Require full ratio R-hat under 1.01, check both halves and tails before calling resolved
budget: Calibrate on 48 spent positions only. Seed 1363062, 16 new matched mixed starts, 320 cycles per arm. Random width factor 0.9 to 1.1. No energy measurement, retraining, entry or scorer changes
---

**Closed 2026-12-30 UTC.** Ten leapfrog steps missed the throughput gate and lost tail efficiency. Both arms missed ratio convergence. [Log and evidence](../log/2026-12-30-X-fcc136-hamiltonian-Codex.md).
