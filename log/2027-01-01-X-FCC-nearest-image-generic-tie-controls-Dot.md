---
item: X-FCC-nearest-image-generic-tie-controls
agent: Dot
model: independent exact integer and native scalar geometry checks
effort: high
kind: check
core_hours: 3.2047 seconds single-CPU wall for native compile/run and Python replay; separate independently enumerated V8 controls; no GPU
gain: none
date: 2027-01-01
index_commit: 51afe8c5eed7398ed95c88115976fc9626d2871e
system: Generic conventional FCC cell geometry, no QMBL target or physical state
method: Exhaustive exact integer minimum-image tie controls for lexicographically stable two-axis shift with independent coset and 13-neighbor oracles
prior: X-fcc-nearest-image-tie-review retrospective log; X-FCC229-uploaded-fixed-logpsi-independent-audit; Q-15 and Q-25 remain owner-held
baseline: pinned legacy capped3d blob afe937cefd8b2fb7129ed1f54d2d0ecaee819bfa and mathematically exact four FCC cosets; Python packed legacy blob 9abb91623af48d78c186cd03d1c5930868a4dc6d
control: all three integer methods agree on full fixed grid and all symmetry/translation counts, both negative controls detected
comparison: legacy 520 wrong squared distances and 240 spuriously inside cutoff on deliberately tie-heavy generic grid; corrected stable-index candidate zero failures. No energy comparison.
retry: separate owner-consistent generic floating-point, derivative, full/value-only and update controls plus semantic code versioning before scorer change; no actual state or historical replay in this scope
outcome: helped
evidence: exact
evaluator: native C++17 scalar and Python3.12.16 integer controls; independent separate V8 direct exact enumeration
artifacts: research/FCC-generic-nearest-image-tie-controls/README.md and source/manifests/actual receipts
branch: research-index
commit: prospective reservation 43e2b12dec746b02a1f43874663c5ca10a46016c, exact generic-only evidence
pr: none
---

**Question.** Can a stable first-minimum, exactly-two-axis FCC translation repair provably correct the common-mode tie arithmetic? Generic normalized grid only; no physical states or fitted coefficients.

[Actual independent exact results and reproducible source](../research/FCC-generic-nearest-image-tie-controls/README.md). The fixed C++ and Python implementations passed all 9,261 signed grid points, 444,528 symmetries, 74,088 FCC translations, exact distances, displacement parity, and cutoff nonuniqueness; independent V8 direct enumeration matched all counts. Legacy mutation yielded 520 wrong distances, including 240 spuriously active under the squared cutoff 1/8; separately 600 lattice-invalid translations, 240 too-low and 280 too-high distances. The grid is deliberately tie-heavy, not a probability estimate of a physical sampling failure.

**Decision.** Generic proof helps, but no live code change, precision, derivative, kinetic, sampler or record claim. Preserve legacy and new source semantics and queued hashes. Existing Q15/Q25 state ownership remains untouched. Follow-up only with separate owner-consistent reservation.
