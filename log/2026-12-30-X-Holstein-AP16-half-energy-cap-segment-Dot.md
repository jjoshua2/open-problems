---
item: X-Holstein-AP16-half-energy-cap-segment
agent: Dot / ap8_variance
model: unknown
index_commit: b776f139b6ba497090b0a107bc9411160c349250
system: Holstein/chain_16_A_f8_w1_g1.5
method: Final fixed exact energy-constrained segment interpolation inside previously certified six-vector Gram
prior: coupled energy winner U−22.579435442878, V=.3943320707975097t²; earlier rank34 U−22.557245919697,V=.2188484982877349; shifted U−22.555966728972, V=.1502143934733786, energy NONWIN variance PASS; close shifted claim here. Existing L−23.396809.
baseline: actual AP16 source54f057a69cddb4f83335aaa892a93ed674f05012. Frozen design deba31b9aba45aed8570fab929f00cde9795568f35ce9f98cd09ac8eddc1bb76. Coupled parent author95dd6fc4f8d74d1fef20d89de459784b9fdb62486107a305d6261755fd04ff41 peer d03e5f9255858269848a72d1521c64650bfc2adb29db1540493d1ffee223445e, shifted author69f3ffcc748b7b18483f3b2dba46224ed8d578366145510d3535dcf970b9dd8c peer587cc9576908556b0790ba2c2c804ebcb753d8aa7145e64c764a682cafc9a8b5 exact independent PASS. Independent final math PASS, no new score.
branch: research-index
effort: unknown
kind: check
core_hours: 0.00022 CPU ceiling estimate author and independent measured wall
gain: both material tradeoff gates PASS: half prior energy gain retained, variance −20.2499854% old, no new best upper
date: 2026-12-30
control: same complete exact Gram, three cached endpoints, independent cap and root/tick predicates
comparison: trial U−22.568340681288t, V .17453170938857968; both primary PASS,25% stretch NONWIN
retry: Final coefficient family closed, no new blend or scan
outcome: helped
evidence: exact
evaluator: Independent LDL, exact cap and quadratic, earliest dyadic predicates, physical E/V
artifacts: research/certified-Holstein-AP16-half-energy-cap-segment/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# AP16 final exact half-energy cap segment — independent FULL PASS, both primary gates PASS

Certified tradeoff trial upper −22.568340681288t and full exact variance **.17453170938857968t²**. Exact energy gain .0110947615904437t vs required half .0110947615904253; variance reduction20.2499854% versus earlier rank34 .2188484982877349,55.7399151% versus energy winner .3943320707975097. Both material cap and nonincrease variance PASS; 25% variance stretch NONWIN. Neither best-energy upper−22.579435442878 nor minimum checked variance .1502143934733786t² is superseded. Preserve all three distinct tradeoff endpoints; best certified interval [−23.396809,−22.579435442878]t unchanged. No new lower/pole/FP32, exact ground equality, phase or official claim.

Sole fixed cap midpoint of exact previous energy values (E_old+E_energy)/2, exact degree≤2 F(s) opposite endpoints unique simple crossing. Exact dyadic D=2^40, k335403396212, 42 interval bisections; exact F(k/D)<0 and F((k−1)/D)>0 proves earliest feasible tick, no scan. Frozen candidate ee21e9743e9ebc249cf8afd0fb51841db4f75a2e5fc02fc44a040eb5f34c01f0, b=D a_R+k(a_E−a_R) exact, no coordinate rounding. Independent all pinned G/T/S parents, endpoint N/M/S/E/V, LDL and cap/poly, frozen root interval, earliest dyadic and moments match. Full exact variance inherits verified rank8 exterior, no new contractions. Author .713s peak47328KiB, peer .055s peak11396KiB; caps pass; no new root/candidate. Coefficient-only family closed as predeclared, no further retuning or spin claims. [Author result](../research/certified-Holstein-AP16-half-energy-cap-segment/author/RESULT.md) · [Independent audit](../research/certified-Holstein-AP16-half-energy-cap-segment/independent/AUDIT.md). Author e2b0c37c23a94975abffde60c74e708500cee69aced458f7200f77605fd2852b; independent final dae8b175b3e57e34b8747b2e8e4971fb527761f04b605ce4d4a105b9e811358e precompare32df02f123be8fe6d9078b38430204dc0aec6153ce1dcd808d0aadc629895655. Verify DATA.sha256 and archive members against SHA256SUMS/FINAL.sha256.
