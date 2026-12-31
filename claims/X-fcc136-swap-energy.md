---
item: X-fcc136-swap-energy
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T19:37Z
branch: gas-energy-headroom
index_commit: 914e7b642ec01f3f4ee8ac03d274d2674e94267e
system: HEG3D/fcc_136_P_85_51_30
method: Fresh paired local energies with the tested mixed launch, opposed spin starts and exact swaps. Compare the frozen robust trial with #465 on its parent density. Separate solver trial from Claude's rounds checks
prior: E-437, X-fcc136-mixedcheck, X-fcc136-long-swap. The prior 8-chain log-only test met the ratio, spin and parent log gates. Earlier short energy comparison was inconclusive
baseline: #465 parent 6f1ba272 at -22654.98 +/- 0.63 microHa/e and robust 8a38b332, strict fd7178a1. Listed -22439 +/- 0.7
change: Two fresh groups with 4 high and 4 low D starts per group, fixed trial, 128 burn and 2048 production cycles with 10 drift, 2 plain and 8 unlike exchanges. Monitor logs and D every cycle, both energies every eighth cycle
gate: Primary raw parent minus trial above 0.03 microHa/e and 3 times larger chain or blocking SE, both seeds and starts positive, no sign reversal on deletion, ratio D and log R-hat below 1.01 full and halves, both kinetic and start checks within 3 errors with no failed energy diagnostics. Report parent discrepancy, tails, x64 extremes, no adjusted rescue
budget: 1363071 and 1363072, 16 new chains total, 32768 log observations and 4096 paired energies. No reuse of old chains or changes to upstream entries
---

**2026-12-30 20:36 UTC.** At least thirteen of 32 production chunks saved, spanning both seeds. Opposed starts and fixed burn completed. Both warm-up swap acceptance rates were about 18.5%. Keep the frozen timing and energy grid. Pause for failed parity, non-finite samples or bad position digest. Judge on both full groups with split diagnostics.

**Closed.** Mixing passed, but +0.04706 ± 0.02706 µHa/e missed the gain gate. Retain the sampler and keep #465. A separate confirmation uses new chains. [Log and evidence](../log/2026-12-30-X-fcc136-swap-energy-Codex.md).
