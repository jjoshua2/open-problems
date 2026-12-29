---
item: X-mps-d1100-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
outcome: success
evidence: improved-verifier exact contraction (verifier PR #14 + memory-only diff), qualified warn; NEW PR #631, CI validate pass
---

# MPS D1100 improved-verifier scoring — success, PR #631

Mark post-warning approval + "Im ok with scoring using our improved verifiers".
Checkpoint J1J2-square_64_O_0.8-D1100.h5 sha256 912d8e87 verified.
Equivalence: tests/test_mps_blocks.py J1J2 all equal, max deviation 1.1e-14.
Plan cost: Sz blocks stored 2.43 GB, 29.5 Tflop / 5.23 GB (dense 1883 Tflop).
Unmodified PR14 mps-score OOM twice (sector plan held alongside H plan; peak
after site 32). Memory-only diff (identical math): free site blocks after
sweep step, free H plan before sector plan, --n-samples 0. One run killed by
runtime restart at site 16-24, rerun idempotent.
Final: E/site -0.5054886596134627, status warn, qualified True, gates
format/size/real/sector/stated-energy pass, sampling warn (skipped),
sector deviation 2.0e-15. 27.2 µ/site below #228 -0.5054614099.
NEW PR #631 (branch submit-j1j2-square64o08-d1100-muse-20261228 @a5c4057),
CI validate/comment/dispatch success, mergeable. #228 untouched.
Maintainer remeasure: unmodified v1.14.3 >=16GB or PR14 merged.
