---
item: X-verifier-17-runtime
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2027-01-01T03:50Z
branch: audit/dec31-heg17-budget
index_commit: 073c76b9fe0a148e839ece0f186165c2d45dace1
system: HEG2D/square_37_P_37_0_40
method: Measure separate time budgets for the two ordinary samplers of frozen PR 17 at 50ee1029
prior: X-verifier-dec31-release-audit, E-209, E-488, X-pair24-17-approved-muse
baseline: Original 53057245032 job 164293382636 stopped during local energy at 49,152 of 65,536 draws. Checkpoint 21f4c287d6bdf9baf86444e39a98bd1eb57fba195dc0505646feafd689e7dd46
change: Time move and local energy paths separately and size separate hosted jobs only if both fit with margin
gate: Same source, Hamiltonian, weights, two seeds, full budgets and all original gates. No energy from timing probes or incomplete attempts. Only compare a qualified pair, no rank on unreliable errors.
budget: Up to 30 minutes of wall time for bounded timing checks. At most one replacement pair with 20310017 and 20320017 if feasible, below 6 hours per hosted job. Stop on evidence mismatch, insufficient throughput, existing work or first failed score.
---

[Original screen](../audit/verifier-dec31-release/jobs/53057245032/164293382636/17/summary.json) remains final for that attempt. No resumed private state. The earlier X-pair24 and refit claims are done. This task checks runtime only for the frozen December 31 pair. No refit, live pin change or submission.

**December 31, 11:03 p.m. Eastern.** [Timing and controls](../log/2026-12-31-X-verifier-17-runtime-Codex.md) support splitting after a full first card. The only replacement is [run 53085787124](https://github.com/jjoshua2/verifier/actions/runs/53085787124) at 43132af71effbc1088281e8a71705c8110becaf1. No further launch authorized.

**January 1, 8:47 a.m. Eastern.** Closed unresolved. After three CPU mismatches the compatible [fourth host](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164472304295) reached the time gate during second-sampler local energy. The handoff matched exactly. The [final evidence](../log/2026-12-31-X-verifier-17-runtime-Codex.md#final-outcome) records 61,440 complete draws and 3,680 partial energy rows. No pair estimate. The original and the one recovery are final.
