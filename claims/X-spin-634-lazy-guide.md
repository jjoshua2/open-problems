---
item: X-spin-634-lazy-guide
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T21:46Z
branch: research-spin-lazy-guide-20261229
index_commit: ee5dbbf54899eb75e7cd0ffe0aac8cd541e25216
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Defer unused FP64 determinant row updates, separate setup from sweep timing and compare identical guided paths
prior: X-sq196-06-634-guided-burn-timing, X-spin-634-burn-kernel, X-verifier-fast-resume-integration, X-spin-634-fast-resume-pair
baseline: Research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a, frozen square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, current #634 head 35544e56dcf131e3e9c668c036489b79feea6de9
change: Materialize only the block rows needed by an exchange in the same arithmetic order. Compare per-process CPU time against wall time. Test corrected cold projections.
gate: Predeclare seed 97634021 for 4096 held-out guide paths and 97634029 for full-width validation. Require byte-identical endpoints, event streams and metadata on held-out paths and at least 5 percent lower median CPU cost, with a paired interval favoring the change. Preserve warm-up, kernel checks, full acceptance and production.
budget: Separate CPU probes limited to one worker at a time for routine timing, up to two CPU hours. No new scoring attempt. Keep c33ce403 and the live directory frozen. Stop any change that alters a decision.
---

**Overlap check.** This is a separate performance experiment on archived inputs. X-spin-634-fast-resume-pair owns the full pair, X-spin-tail-stability owns the earlier feasibility study. No change to any scorecard, sampler count, verifier pin or submitted entry.

**Progress.** Reserved on December 29 before compute.

**Progress, 2026-12-29 at 22:24 UTC.** [PR 29](https://github.com/jjoshua2/verifier/pull/29)
has the implementation. The [path comparison](https://github.com/jjoshua2/verifier/tree/19f944f4d8ab837899bf63a2b1ee86af3edfbe2f/experiments/lazy_guide/compare.json) saved 17.3% of median
CPU time. All [814,380 decisions](https://github.com/jjoshua2/verifier/tree/19f944f4d8ab837899bf63a2b1ee86af3edfbe2f/experiments/lazy_guide/decisions.json) matched. All 18 focused tests
passed. The full-width timing and broader regression checks are still pending. See the
[timing audit](../VERIFICATION.md#reading-the-634-timing-warning).

**Completed December 29, 22:47 UTC.** [Results and limitations](../log/2026-12-29-X-spin-634-lazy-guide-Codex.md).
All 44 distinct cases passed. Both full-width trajectories matched at all four steps.
Elapsed time for those steps fell 17.2%. [PR 29](https://github.com/jjoshua2/verifier/pull/29)
is ready for review. No change to the running pair or research pin.
