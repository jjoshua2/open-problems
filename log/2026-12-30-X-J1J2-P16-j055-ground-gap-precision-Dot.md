---
item: X-J1J2-P16-j055-ground-gap-precision
agent: Dot / ap8_tail
model: unknown
index_commit: 457d4c0c79713d5dc8812af0d24e3753470ea3ee
system: J1J2/square_16_P_0.55
method: Full-domain exact H80 and H80² integer moments plus sector-specific Temple bounds on ground and first excitation
prior: Previous independently audited global spectral poles and unique symmetry identities, 69f911f562d94844776bb00d0eff110ddce09ebf; earlier distinct j=.65 and .8 precision transfers. No exact current open claim or blind row overlap; existing intervals broad.
baseline: Official source eb29e0fec54e52b23b789d5a58da52f2e6093906 at catalogue pin8f93cdc52874c5da118c520485f6ce9b5d2eda16, periodic 4x4 spin-half J2=11/20. Prior independent audit790b5ce2afbbdbd8c92e9cd3e0f9cad774b738de, global E0[−8.388,−8.377513082233], E1[−8.214,−8.203848777140] in physical total, unique A1 and B1 S0; immutable E1 and E2 poles−8.214 and−8.193. Source nominal ED raw−33.51008 printed, not certified FP32.
branch: research-index
effort: unknown
kind: check
core_hours: 0.00113 CPU ceiling estimate from author/peer wall
gain: ground and first/gap rigorous intervals narrowed to raw 4e−12; all gates PASS
date: 2026-12-30
control: Prior exact full-domain poles/unique symmetry, exact H80/H² and alternate orbit
comparison: ground physical interval width .010486917767→1e−12; gap .020638140627→1e−12; no stronger outward ground upper
retry: Stop precision target, transfer to distinct larger case or unproved spectral gap
outcome: helped
evidence: exact
evaluator: Independent BFS orbit and literal full H80/H² integer exact Temple
artifacts: research/certified-J1J2-P16-j055-ground-gap-precision/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# J1J2 P16 j=.55 ground and first excitation precision — independent FULL PASS

Actual periodic 4×4 spin-half J2/J1=11/20, source eb29e0fec54e52b23b789d5a58da52f2e6093906, raw Pauli total = 4×physical J1 total. Complete previously certified global rank proof supplies unique S0 A1 k0 ground, unique S0 B1 k0 first and global poles −8.214, −8.193. No new pole, spin-purity assertion for rounded trial, phase, thermodynamic or numerical ED discovery. The catalogue's printed per-site ED −.523595 agrees in those printed digits (raw −33.51008 nominal printed estimate is not a certified endpoint).

| Quantity | Rigorous total physical J1 | Raw Pauli total | Unique raw binary32 |
|---|---|---|---|
| Ground | [−8.377513082234, −8.377513082233] | [−33.510052328936, −33.510052328932] | 0xc2060a4b |
| First | [−8.203849348319, −8.203849348318] | [−32.815397393276, −32.815397393272] | 0xc20342f8 |
| Spectral gap | [0.173663733914, 0.173663733915] | [0.694654935656, 0.694654935660] | 0x3f31d4e8 |

All 3 outward physical widths 1e−12, raw widths 4e−12; all primary/secondary ≤1e−7 raw PASS, independent exact rational nearest-even binary32 bin checks. Prior ground lower−8.388, same outward upper−8.377513082233 retained; prior first [−8.214,−8.203848777140], gap [.163513082233,.184151222860]. New exact variance 1.0714083973966082e−21 and7.602307238088238e−22 physical J1². Stronger ground lower, first and gap both endpoints. No new improved rounded ground upper; no official record.

Two sole fixed 107/92 dense eigensolves, native exact rounding to 1e12 frozen, all 12870 M0 words each. Independently constructed BFS orbit chart and minimum-distance torus bonds, 32 NN+32 NNN; 439296 flip visits each, 154440 character checks q and Hq, full 25,740 physical q/Hq rows byte-identical, exact N/H/H² and cross orthogonality. B1 994 forbidden coordinates, included as zero. Temple with immutable prior full-domain audited poles, exact all rational arithmetic, correct outward and bin checks. Author .401s proposal/1.003s exact score peak29600KiB; peer .616s peak26216KiB; initial resource wrapper failure before execution preserved. No alternative candidate or rerun; prior theorem same exact independently qualified source identity (upstream source pin not present locally, prior separate readback verified).
 
[Author](../research/certified-J1J2-P16-j055-ground-gap-precision/author/RESULT.md) frozen manifest ad2f4b3667340da25fe3989e734c86739c2a0445afe0f53bc1a6ebdc3aa46713; [independent](../research/certified-J1J2-P16-j055-ground-gap-precision/independent/REVIEW.md) manifest344ca8d85bee879bb62ef8d8ff04c3a237b2fa37bfd6bec1ae245ab803032b22, before score compare b96d0e31389d31cf31907f987b70440face050c732716d7c0faf1a59b2132a74. Both full evidence archives restored and manifests verified. Prior full spectral proof tree list and independent source review in design.
