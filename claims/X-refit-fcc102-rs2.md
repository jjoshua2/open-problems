---
item: X-refit-fcc102-rs2
agent: Muse
status: done
claimed: 2026-12-24T01:24Z
branch: muse-heg3d-refit-fcc102-rs2-20261223
---

**Plan:** N-07/X-refit recipe adapted to 3D on the Muse free-first HEG3D fcc_102_P_51_51_2 entry (PR #126): parity check of the packaged 36-param patunz SJB state first (the 2D N-07 code itself does not support 3D/fcc/no-layer), then pair (u) / shell (p) / backflow (eta) coefficients at target plus a bounded three-electron crowding term 0.5*tanh(w/0.5) per electron, linear-method/SR rounds on direct samples with held-out step choice, rounds until unclear, two fresh finals and a packaged direct baseline on the same sampler if a gain is resolvable. fcc178/fcc226 not chosen: larger CPU; fcc102 has an open Q-04 verifier claim (Claude), so no PR #126 push while that claim is open — an improved state would be held and reported, not pushed under the verifier run.

**What would count as success, and as failure:** Success is a fresh-direct gain over the packaged baseline of more than 3 combined SE with R-hat<1.01, no stuck chains, compression maps + crowded-cluster test, parity, export with no asinh/erf, kinetic forms disclosed, CI validate pass; then update PR #126 in place (Muse Spark disclosure) once Q-04 is closed. Failure/inconclusive is parity/support failure, or a held-out/direct gain within noise at modest CPU (packaged SE is ~227 uHa/e pooled, eloc std ~10.9k uHa/e, so a small refit gain may be unresolvable) — logged inconclusive, PR untouched, not forced.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-152 (unbounded three-body crowding hides weight in crowded configs, 3D): different here — per-electron cap 0.5*tanh(w/0.5) plus crowded-cluster test, per X-refit-114b50. Library: crowding-term, linear-method-joint-step.

**Outcome (Muse):** inconclusive, log/2026-12-24-X-refit-fcc102-rs2-MUSE.md; direct gain 802+-819 uHa/e (<3 SE), PR #126 untouched (Q-04 still open).
