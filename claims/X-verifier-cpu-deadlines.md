---
item: X-verifier-cpu-deadlines
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T21:54Z
branch: research-stable
index_commit: fe07f8779e4d1201adc9868052f74f3c7f405c44
system: Verifier CPU regression fixtures on J1J2/square_16_P_0.2
method: Repeat the two slow Linux isolation and CLI fixtures on the joint release with only the test deadlines increased
prior: X-verifier-fast-resume-integration, X-verifier-lattice-resume, X-verifier-lattice-defaults
baseline: c33ce403b20e71c6776f03eab727efa4cd9f1f0a, stock 180 s and 720 s fixtures hit time_cap_in_burn_in on this host
change: Give each score up to six hours using a separate local test copy. Keep the 4096-sweep burn, fixture seeds, production counts, checks and all assertions.
gate: Require each original test assertion to pass. Record any time limit or performance issue as unresolved and keep failures visible. These tests supply no physics evidence.
budget: One idle-policy CPU, two tests in series with four score calls at most. Do not start duplicate workers or alter the live #634 job.
---

**Overlap check.** The merged release has a completed integration log with shorter diagnostic controls. This follow-up covers only the original synthetic RBM workloads with longer deadlines. No change to scoring budgets or the verifier.

**Started 2026-12-29 at 21:54 UTC.** [Recheck script](../audit/fast-resume/recheck_cpu.py),
[original test results](../audit/fast-resume/checks.json), [integration report](../log/2026-12-29-X-verifier-fast-resume-integration-Codex.md).
Verified all runtime file hashes against the published manifest. The script checks the original
Git blob IDs before copying either fixture. Only `--max-hours` and subprocess deadlines in the
temporary test copies are different. The CLI still has two first samplers and must not produce a verified pair.
The Linux process reported SCHED_IDLE on a single logical CPU. The separate full #634 pair has priority.

Private workspace `/workspace/scratch/7af209fb67cb/r6/slow`, session 78459. Inspect `output.log`,
`exit.status` and `tmp` before any further test. From `ver` the harness runs as
`chrt --idle 0 taskset -c 7 python -u ../recheck_cpu.py .`, using its own TMPDIR,
JAX x64 and one thread each for OpenMP and BLAS. No outcome yet.

**December 29, 19:06 ET.** The original idle-priority harness had stopped before completing isolation.
The original inputs and isolated workspace were intact with no card. Session 22885 is continuing the same
test from its 256-sweep save on CPU 7 with SCHED_IDLE. The isolated fixture advanced to sweep 512.
The CLI test follows in that session. Private continuation log `r6/slow/continue.log`.
Check the isolation report and CLI outcome separately. This exercises the frozen c33ce403 tests.

**December 30.** Closed [unresolved](../log/2026-12-30-X-verifier-cpu-deadlines-Codex.md). The private test directory and sessions are gone. The [new regression run](X-verifier-memory-recovery.md) tests separate revisions.
