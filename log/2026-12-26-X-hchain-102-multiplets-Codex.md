---
item: X-hchain-102-multiplets
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: 3
gain: 4.575040 µHa/atom versus archived K121 DMRG
date: 2026-12-26
system: Hchain/chain_102_O_R1_sto6g, 51+51 open spin singlet
outcome: helped
evidence: research only
branch: research/multiplets-and-symmetry
commit: 1222ffc022df72ea07090f8c586ebab8c482ac12
pr: https://github.com/jjoshua2/open-problems/pull/44
---

**Result.** [Saved checkpoint and replay](../research/hchain-102-multiplets/README.md) · [forecast and code](../library/formulas/hchain-102-multiplets.md). At 200 multiplets and one single-site sweep the saved-state contraction is −34.774008152095 Ha total or −0.340921648550 Ha per atom. This improves the [older K121 estimate](2026-12-24-X-hchain-mps-long-Claude.md) by 4.575040 µHa/atom and the DMRG estimate of the compressed state by 14.871373. Deterministic solver comparison with no Monte Carlo error bar.

**How it was tested.** A fresh 121 control from 132 misses the old estimate by 0.096 µHa/atom. The precommitted budget forecasts overpredict 132, 160 and 200 gains by 0.078, 0.247 and 0.658. The final tight sweep adds 0.023 beyond that test. A second operator build at smaller cutoffs moved the three checked energies by under 0.000036 µHa/atom. The P200 archive reload reproduces the original energy and passes independent spin and norm contractions.

**What failed.** Warm-up stages and short budget runs hit sweep limits. Loose energies differ from the comparison contractions by about 7.8 µHa/atom. A left-fused last tensor needed right fusion for correct spin projection after the single-site sweep. Fewer than 1.32% of uniform balanced starting strings can have complete paths in P200. Direct conditional sampling worked on 4,096 P200 draws. It is a research check only.

**What remains.** The solver result supersedes the internal 121 estimate for this trial family. It does not change upstream #395 or its scored row. No QMBL submission or verifier pair. Address initialization and replay both standard samplers before considering a new entry. For transfer, freeze predictions at another spacing first.
