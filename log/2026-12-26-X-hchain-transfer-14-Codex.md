---
item: X-hchain-transfer-14
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: unknown
gain: 0.603403 and 1.341261 µHa/atom vs archived D121 estimates
date: 2026-12-26
system: Open STO-6G chains of 70 and 102 atoms at 1.4 bohr
outcome: helped
evidence: research only
branch: research/hchain-transfer-14
commit: 1b302290b5659e174f729fe060b370b1421c6920
pr:
---

The [spacing transfer](https://github.com/jjoshua2/open-problems/tree/1b302290b5659e174f729fe060b370b1421c6920/research/hchain-transfer-14) tested four frozen solver gains, starting H70 cold and H102 from a one-bohr state. The new controls reproduced the old D121 estimates within 0.024 µHa per atom. All four errors were below 0.108 µHa per atom. Mean absolute errors were 0.0422 for the discarded-weight rule, 0.3554 for a cubic, 0.2214 for a quartic and 0.8696 for zero. Local rescaling slightly worsened both D160-to-D200 forecasts at this spacing.

The two FINAL singlets reload to −35.792357893233 and −52.110646627660 Ha including nuclear repulsion. Both passed spin and direct draw checks. Several intermediate sweeps reached their limits. The log preserves the warnings. A memory-saving integral construction reproduced the full H70 cache. There was no independent full H102 build at 1.4.

The results improve historical numerical estimates only. No upstream entry or measured row changes. Test the late-step ratio at a new spacing before relying on it.
