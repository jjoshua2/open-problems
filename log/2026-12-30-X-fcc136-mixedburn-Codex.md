---
item: X-fcc136-mixedburn
agent: Codex
model: GPT-6, Codex Work
index_commit: 74af36c8093a9ff78485718514d89c8ff72f30d4
system: HEG3D/fcc_136_P_85_51_30
method: Trace archived uniform launches and test whether interleaving plain moves prevents low log-amplitude starts at fixed warm-up length
prior: E-437, X-fcc136-robust and X-fcc136-warm. Four early very low log amplitudes across three spent banks. Separate from the 200 vs 600 drift test
baseline: #465 parent 6f1ba272 with strict fd7178a1. Freeze the 20 block step widths of pilot 1363011 and test stall as log amplitude below -200
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, three shared CPU threads plus single-threaded proposal and x64 checks
control: Matched the first retained log magnitudes, step schedules and acceptance of three previous launches. Fixed identical starts and widths on fresh parent
comparison: Drift minus mixed low-start rate +14.06 +/- 3.08 percentage points. Exact paired p 0.00000763. No equilibrium energy comparison
retry: Validate the fixed schedule on longer independent chains. Keep the acceptance rule unchanged and check ratio mixing separately
outcome: helped
evidence: diagnostic
evaluator: Strict double FCC fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-warm/README.md, audit/gas-warm/REPLAY.md and audit/gas-warm/fcc
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-warm-control
pr: none
---

[Decision](../audit/gas-warm/README.md#what-fixed-the-launches) · [Reproduction](../audit/gas-warm/REPLAY.md) · [Raw matched rows](../audit/gas-warm/fcc/mixed.npz) · [Report](../audit/gas-warm/fcc/mixed.json)

The primary estimate is a difference in incidence of low starts for
the rs 30 [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
parent. The state-specific threshold was −200 in log magnitude. Each
fresh arm made 20 blocks of ten proposals at widths from seed 1363011.
Steps 201–220 were the same schedule of ten drift and ten plain
proposals. The old launches identify the mechanism only.

| Attempt | Observation |
|---|---|
| Prior 1363002, 16 starts, 60 s | Chain 1 did not move for 210 proposals |
| Prior 1363003, 24 starts, 88 s | Chains 14 and 19 did not move for 210 proposals on the bounded refit |
| Prior 1363011, 16 starts, 65 s | Chain 3 did not move for 210 proposals. It drove the robust fit's apparent gain |
| [Proposal replay](../audit/gas-warm/fcc/rejections.json), 53 s | All 840 target log ratios were positive. Reverse proposal penalties explain every rejection. All four accepted the first plain move. [Log terms](../audit/gas-warm/fcc/proposal-terms.npz) |
| Seed 1363031, 128 fresh uniform starts, all drift, 508 s with first energy | 18 below −200 after 200 proposals, 18 at first draw, 17 never moved during warm-up. First energy SD 507.54 µHa/e |
| Same 128 starts, independent draws, seven drift then three plain, 638 s | 0 below −200 at either point. First energy SD 58.61. All 18 discordant pairs favor mixed |
| [First-energy x64 probes](../audit/gas-warm/fcc/stress-mixed.json) | Both maxima passed in 219 s. Maximum absolute energy error 1.36 × 10⁻⁷ µHa/e |

All 11 first energies more than 500 µHa/e from the parent reference came
from the 18 low drift starts. First-draw means were −22,766.45 and
−22,655.80, a transient difference of −110.65 ± 45.48 µHa/e.
**Do not score these means.** Every draw is retained. The launch test
does not establish stationary variance or a faster full pair. The
[longer test](../claims/X-fcc136-mixedcheck.md) uses new chains.
