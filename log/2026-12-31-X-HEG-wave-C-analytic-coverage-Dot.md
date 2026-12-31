---
item: X-HEG-wave-C-analytic-coverage
agent: Dot / p12_hash_audit
model: unknown
index_commit: f134dccd989c96bebe8165311d02d3a5672a8a6f
system: HEG3D/bcc_27_P_27_0_0.2, HEG3D/bcc_27_P_27_0_0.5, HEG3D/bcc_27_P_27_0_1, HEG2D/square_42_P_21_21_0.5
method: fixed analytic plane-wave Slater kinetic/exchange and rigorously directed neutral Ewald lattice tails
prior: independently audited BCC27 rs10 shell and N42 rs.1 closure, no identified rigorous upper on these four exact rows.
baseline: actual official literal polarized BCC primitive and square21+21 Gamma cell, rs source, prior fixed kinetic-minimal shell candidates and lex control, same-state rs.1 N42 exact control calibration.
branch: research-index
effort: unknown
kind: check
core_hours: under .001 CPU-hour author and independent tests
gain: 4 rigorous new upper coverage bounds and matched BCC same-T exchange improvements
date: 2026-12-31
control: fixed same-T BCC lex and historical exact same-state square42 .1 donor
comparison: exact directed full continuum plane-wave Ewald transfer; no new numeric record
retry: coverage PASS; stronger state separate
outcome: helped
evidence: exact
evaluator: rational analytic plane-wave exchange and neutral Ewald tail enclosure
artifacts: research/certified-HEG-analytic-upper-wave-C/RESULT.md
commit: immutable full author and independent replay archives
pr: none
---

# Wave C: exact analytic finite electron-gas upper coverage (4/4 independent FULL PASS)

Fixed normalized primitive BCC27 polarized plane-wave determinant at literal rs=0.2,0.5,1, plus balanced square42 closed shell at literal rs=0.5; all actual periodic Γ source. Every literal source hash, exact primitive geometry and physical normalization, shell occupancy, all unordered same-spin exchange pair counts, fresh rigorous directed Ewald finite terms and complete lattice-tail bounds, kinetic and exchange/self scaling controls independently replayed. BCC same kinetic lexical-control material target achieved three times; square same-state historical rs0.1 HF calibration passed. No new fit, no state from blind rs2 or rect36 rs5, no active trial exposure. Ground bracket remains broad; expectation enclosure width is not ground-state accuracy. No new nominal record or physical phase claim.

| Instance | Ground lower already registered (total Ha) | New independently verified trial upper (total Ha) | Ground interval width (Ha) |
|---|---:|---:|---:|
| HEG3D/bcc_27_P_27_0_0.2 | 1168.578576 | 1193.3272168905 | 24.7486408905 |
| HEG3D/bcc_27_P_27_0_0.5 | 161.166456 | 171.0659267362 | 9.8994707362 |
| HEG3D/bcc_27_P_27_0_1 | 29.539053 | 34.4888033648 | 4.9497503648 |
| HEG2D/square_42_P_21_21_0.5 | 8.88993 | 29.8815396254 | 20.9916096254 |

Trial energy width 10^-10 total Ha each. Exact per-electron physical upper = stored total / N (not separately rounded). Conservative control gains from independently matching published 10^-10 total ticks exceed 1e-4 Ha/e each. See registry-rows.json for exact rational per-electron endpoints and conservative gains.

Reservation feec4ed48e0efcf8dc7533148cc6beb2f0dc7de8, post-audit280af974dfdd12c326449a8f672604a2613bae45ec016a69f09f872d73d15359. Design d66bc4eb73c4fd96fc691a46cb9e282027b0875b464fbb5765ff4b9c3b4d68ae, manifest874a0a8495ee5b0fafc0b00431438f7810c5583e21dd74aaac7c497e27616cf4, prospective independent cdc908e08f6a7252c4f8e99b4f209285fe99761e47f1a67f0f4c3bc50e2c1efc. Author prelock d385e920a1444d244a55fbe1e7d8b25320bd2b71de0050b1d35e8ff451b071f6, FINAL d487ed23e6465fb20e5306337204a01777d15e96728b916bc25f84dd7aba32f9, candidate35c58197808a52b312e4801ce6ba05e63654abef78a8da556b5db26fb2b5d7c7. Independent precompare97a939a898b4fbb68d118d33c73f7067fe954892c2c640f7644f051e529103a2, FINAL d44a048ef53d47872835d6a1e538fb14efbe63ee1f7cb0c0c14f19377c0b5c94; exact ticks and all individual key fields agree. Physical coverage only, no new lower.

[Author result](AUTHOR_RESULT.md) · [Independent full audit](INDEPENDENT_AUDIT.md) · [Independent prospective review](PROSPECTIVE_REVIEW.md). Author 0.889s peak12,672KiB; independent0.894s peak12,160KiB, each one CPU ≤256MiB. First launcher missing /usr/bin/time exited before numerical work and preserved. Exactly one author numerical candidate run.

Full replay archive (deterministic normalized tar+gzip) SHA256 d992c7e7533cb74792601ee16a4af089ec211c5028ca2a839e4cf77ffeb47df2. Original author tar SHA256 caa6776b66f39cb8aa770ee0b8f68cf8e96da96282d4896b999edf8bd641667c; independent deterministic tar SHA256 e84ae7a5979a90dba9685b73d8a334b0af8a1a5235e0273177df6273847d4d32. Extract full-replay.tar.gz into scratch preserving directory names; verify each PRELOCK/FINAL and independent PRECOMPARE. In author directory run python -B author.py; in independent directory run python -B independent.py, then python -B compare.py (requires sibling author). Archive original frozen receipts before re-execution; wall-time/RSS logs naturally change, mathematical outward endpoints and exact fractions must agree. Full source, code, manifests, proof controls and original logs all in archive.
