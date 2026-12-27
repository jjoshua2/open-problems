---
item: X-starpair-sc14-rs40-approved-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-27
branch: muse/starpair-sc14-rs40-approved
---

**Plan**

Mark approved 2026-12-27 verbatim: "Approve cloned-code run:
research-stable 2.6.2 verify.py score --heg-workers 4 --chunk-size 4,
seed 2026122701, 8192 samples, sc14/rs40 starpair transfer".
Run that screen on prepared transfer checkpoint
star14_40_transfer.npz sha256 109b7f19... (#51 base + #593
quad/shell/star terms), instance HEG3D/sc_14_P_7_7_40, vs best open
#51 -17830.63 +/- 0.98 uHa/e, listed -17742.5 +/- 0.6.
Pre-screen kinetic_paths/compression/smoothness. If below #51 /
promising, joint refit quad/shell/star (28 params capped), then
tiered upstream score + --second / full pair, NEW PR only, #51
untouched, verifier energies only.

**Decisions**

Gap inside error bars is inconclusive. No usable number is
unresolved. Clear loss above #51 is failed for the transfer as-is.
Prior X-starpair-sc14-rs40-muse and -retry-muse are done/unresolved
(screen timed out in burn-in; cloned-code blocked); this differs by
Mark's named approval and less contention.

[Log](../log/2026-12-27-X-starpair-sc14-rs40-approved-muse.md) — inconclusive, -17829.66 +/- 3.28 uHa/e vs #51 -17830.63 +/- 0.98, R-hat fail, no PR.
