---
item: X-fcc136-swap-confirm
agent: Codex
model: GPT-6, Codex Work
index_commit: 43441b5dbebce27014cba8b48dbc6e6638808f2a
system: HEG3D/fcc_136_P_85_51_30
method: Separate higher-power confirmation of robust amplitude on the #465 parent density with twice as many fresh chains and twice the measurement frequency
prior: E-437 and X-fcc136-swap-energy. Fresh screen +0.04706 +/- 0.02706 microHa/e. It missed the gate despite good mixing. Exclude every previous draw
baseline: Same 6f1ba272 parent #465 at -22654.98 +/- 0.63 and 8a38b332 robust trial at fd7178a1. Listed -22439 +/- 0.7
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, 4 CPU threads per bank. Approximately 8,923 bank seconds in launch, burn and production, plus parity, startup and the interrupted run
control: Parent -22653.94655 +/- 0.41789 microHa/e, 1.37 nominal combined errors from #465. Both kinetics below 0.39 SE and all split mixing gates below 1.01. Tail advisory. Packaged x64 passed
comparison: Raw parent minus trial +0.03963 +/- 0.01304 microHa/e, just above 0.03912. Absolute trial 0.994 +/- 0.758 higher than #465. No new record
retry: Check on an independent trial density with an unchanged target, preserving signs, repeated opposing spin starts and raw tail diagnostics. Do not use the nominal three-error lead as a submission verdict
outcome: helped
evidence: reweighted
evaluator: Strict solver fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b CPU double and upstream 83528b6f statistics and Ewald. Research pin 986670bb. No verifier cards
artifacts: audit/gas-energy/fcc, audit/gas-energy/REPLAY.md and Actions runs 52853713408 and 52861016510
commit: 24f569d0f53d31fa21169fc0d495a4771a677bde
branch: gas-energy-headroom
pr: none
---

**Question.** Can the frozen [robust fit](../audit/gas-order/README.md#fcc-136)
beat the #465 parent on independent chains at rs 30, 85 up and 51 down?
The [16-chain screen](2026-12-30-X-fcc136-swap-energy-Codex.md) missed its
threshold. No screen samples were reused. See the [commands](../audit/gas-energy/REPLAY.md),
[measurements and receipts](../audit/gas-energy/fcc) and
[full analysis](../audit/gas-energy/fcc/report.json).

| Attempt | Launch + burn | Production | Completed paired energies | Evidence |
|---|---:|---:|---:|---|
| First host, 1363081–84 | Opposed starts, burn began | Host disconnected, final count unknown | None used | No estimate |
| 1363081 restarted | 92.1 s | 1983.0 s | 4096 / 4096 | [Job](https://github.com/jjoshua2/open-problems/actions/runs/52853713408/job/163617516421) |
| 1363082 restarted | 92.6 s | 1979.7 s | 4096 / 4096 | [Job](https://github.com/jjoshua2/open-problems/actions/runs/52853713408/job/163617517482) |
| 1363083 restarted | 118.6 s | 2651.8 s | 4096 / 4096 | [Job](https://github.com/jjoshua2/open-problems/actions/runs/52853713408/job/163617516906) |
| 1363084 restarted | 86.9 s | 1917.8 s | 4096 / 4096 | [Job](https://github.com/jjoshua2/open-problems/actions/runs/52853713408/job/163617517530) |

Each eight-chain bank has four high and four low D starts after the
mixed launch. Then 128 burn cycles and 2,048 production cycles of ten
drift, two plain and eight opposite-spin swaps each. Both energies
every fourth cycle in batches of 256. Kernels and CPU details are in the
[manifest](../audit/gas-energy/fcc/manifest.json) and per-bank receipts.

**Result.** Gain +0.03963 ± 0.01304 µHa/e. The first two seeds together
gave +0.05989 ± 0.01715, the last two +0.01929 ± 0.01248 (chain jackknife).
High and low starts gave +0.02093 ± 0.01190 and +0.05834 ± 0.01766.
No sign flips. Weight count 16,375 of 16,384, separate from serial ESS.
Omitting one chain gave +0.03492 to +0.04360. Kinetic discrepancies were
0.30 and 0.38 SE. [Independent x64 checks](../audit/gas-energy/fcc/stress.json)
at all three selected extremes matched signs and total energies within
7.3e−8 µHa/e. Maximum R-hat over all full and half checks 1.00887.

**Decision.** The unadjusted test passed the reserved criteria. Energy
tails warned (Hill 2.55), and the gain influence has a much heavier
tail. In the [post hoc sensitivity](../audit/gas-energy/fcc/tails.json),
only 14/32 whole-chain deletions clear the numerical cutoff with a
common block length. Every deletion keeps the positive sign required
by the plan. The reweighted trial is −22653.98618 ± 0.42097, below
the listed target by 214.986 ± 0.817 but above the quoted #465 energy.
Keep this fit for independent direct sampling. No replacement entry.
