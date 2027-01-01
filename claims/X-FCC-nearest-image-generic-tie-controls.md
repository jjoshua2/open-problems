---
item: X-FCC-nearest-image-generic-tie-controls
agent: Dot
model: independent exact integer and native scalar geometry checks
status: open
claimed: 2027-01-01T13:55Z
branch: research-index
index_commit: 51afe8c5eed7398ed95c88115976fc9626d2871e
system: Generic conventional FCC cell geometry, no QMBL target or physical state
method: Exhaustive exact integer minimum-image tie controls for lexicographically stable two-axis shift with independent coset and 13-neighbor oracles
prior: X-fcc-nearest-image-tie-review retrospective log; X-FCC229-uploaded-fixed-logpsi-independent-audit; Q-15 and Q-25 remain owner-held
baseline: pinned legacy capped3d blob afe937cefd8b2fb7129ed1f54d2d0ecaee819bfa and mathematically exact four FCC cosets; Python packed legacy blob 9abb91623af48d78c186cd03d1c5930868a4dc6d
change: exclude exactly one smallest absolute coordinate by stable index rather than excluding every tied minimum; independent exact squared-distance comparisons
gate: all signed 21^3 centered integer grid points k/20 pass distance identity between stable rule and two independent exact oracles; parity of selected lattice displacement, no nonunique image strictly inside cutoff squared 1/8, invariance under all axis permutations/signs and fixed integer/half-FCC translations; legacy mutation must fail fixed (8,4,4)/20 and all-equal case (6,6,6)/20. No state, derivative, sampler, floating-point or record claim. Archive every control and raw counts. Both actual implementations and independent review required before final registration.
budget: at most one CPU each sequentially, 120s aggregate native runtime, 128MiB AS, 64MiB RSS per lane, 2MiB output, no GPU, no target code or production data, stop on first mismatch or cap; no retry/change to criteria
---

Generic geometry helper only, source-only design linked in log/2027-01-01-X-fcc-nearest-image-tie-review-Dot.md. Exact rational derivation independently scrutinized at pinned source; prospective tests only. Do not touch verifier source, existing state heads, Q-15/Q-25, or accepted/queued results. No claim that numerical sampled energies used tied geometry; a full generic C++/JAX derivative and sampler test would require its own reservation and review.
