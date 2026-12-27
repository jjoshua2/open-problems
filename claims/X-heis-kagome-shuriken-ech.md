---
item: X-heis-kagome-shuriken-ech
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-27T07:25Z
branch: hubbard-x-heis-kagome-shuriken-ech-20261227
---

**Plan:** Evaluate and package Heisenberg/shuriken_384_P. Excluded: shuriken_96_P (reserved; open PRs #246 and #247), shuriken_216_P (open upstream PR #343), edge-centered-honeycomb-4x4_80_P, 6x6_180_P and 8x8_320_P (each has an exact row, so solved, and the verifier does not support the edge-centered-honeycomb lattice), and kagome-10x10_300_P, 12x12_432_P and 14x14_588_P (inside the open claim X-kagome-cpu, whose plan covers the untouched periodic kagome rows) using projected pair states plus local-energy / Lanczos factors on CPU, targeting > 3 SE below listed variational energy on >= 2 independent direct-sampling seeds with Hill > 2.2, then queue research-stable 2.6 verification.

**What would count as success, and as failure:** Success is >= 3 SE below the listed variational energy on >= 2 independent direct-sampling seeds with Hill > 2.2 (k = sqrt(n)), plus matching packaged C++ libfast.so and JAX state.py (< 1e-8) and queued research-stable 2.6 probe/logpsi-check/score. Failure is no state beating the listed variational value under those gates.

**Status note:** Heisenberg/shuriken_384_P, one Lanczos step on the carried pair state, t=0.2: seed 11 -0.438502(102), Hill 2.31, 1920 samples; seed 22 -0.438517(109), Hill 2.51, 1920 samples. Listed -0.4371289. Gaps 13.5 SE and 12.7 SE. Own sampling, not a verifier run. Packaged in research/x-heis-kagome-shuriken-ech on branch hubbard-x-heis-kagome-shuriken-ech-20261227, commit dd4fd39ffe30beb2f465fa0016dc818735b50f6d. JAX vs libfast max |d log psi| 2.3e-13. research-stable 2.6 probe, logpsi-check and score queued behind /tmp/op_verify.lock.

**If this retries something in FAILED.md or OVERTAKEN.md:** No (builds on the paused shuriken_384_P work in X-pyrochlore-shuriken, which was marked free to take on 2026-12-25, with a Hill-safe first-order / Lanczos factor and/or tuned second-order factor).
