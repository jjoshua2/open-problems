---
item: X-Holstein-AP16-shifted-residual-six-vector
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T21:18Z
branch: research-index
index_commit: 43cd9ff847db7aac81957783e6f8a16e26b7398f
system: Holstein/chain_16_A_f8_w1_g1.5
method: Fixed spectral shift residual generalized Ritz on independently verified complete six-vector G/T/S; energy-and-variance tradeoff
prior: five-way joint energy material PASS U−22.579435442878t; variance NONWIN .3943320707975097t² vs old joint .2188484982877349t² with U−22.557245919697. Current independent L−23.396809. Parent trial closed in same commit; new objective distinct.
baseline: actual source54f057a69cddb4f83335aaa892a93ed674f05012. Frozen design9f5cb3a6961434d509c4a0f8ad853083e2ca415133182478b430044fa74eed70. Parent author95dd6fc4f8d74d1fef20d89de459784b9fdb62486107a305d6261755fd04ff41, independently verified full replay d03e5f9255858269848a72d1521c64650bfc2adb29db1540493d1ffee223445e precomparison703ed557c8f5f8a09f6ffa05119679b3665a7ffe5e850b205256faefbd3c1cf4; same complete full H² incl inherited rank8. Independent math PASS. No candidate or score yet.
change: P=M_energy,Q=N_energy exact frozen validated prior energy-state moments, R=Q²S−2PQT+P²G. Objective R/(Q²G)=16[V+(E−E_energy)²]. All63 G/S/R principal minors. Exact generalized degree6 Sturm isolated simple smallest root, normalized adjugate column0, at most256 bisections, exact ratio nearest integer ties-away and inclusive ±16384; exact half-tie gcd only if common root is specifically isolated smallest root, otherwise stop. Freeze sole candidate before full E/V score; no new action banks, direction, objective weights, shift retune or parameter scan.
gate: both exact E no higher than earlier Qj and directed U≤−22.557245919697; exact V≤.75 V_energy. Stretch V≤V_Qj and retain ≥half prior gain in both raw and directed ticks. Preserve stronger energy incumbent even if variance winner U higher. No lower, exact ground equality, pole, phase, FP32 or official record claim.
budget: each 1CPU3min256MiB author/independent, aggregate≥1GiB. Same six exact matrices; no costly action or reconstruction. Stop if root/range/guard fails; no alternate candidate. Independent exact replay before promotion.
---

Actual preclaim start and audit ca01657b8cbd51387bd9453fea5e8f3083f1f61a76c1bb8b67236b623977c7fa clean (one unrelated FCC claim); no blind row overlap. Prior positive lower and energy upper registered separately. User approved continued combined research; publication held. Independent math PASS with explicit half-tie root condition. [Frozen design](../research/certified-Holstein-AP16-shifted-residual-six-vector/DESIGN.md). No new numerical trial before this reservation.

Independent exact replay PASS; shifted candidate variance PASS V=.1502143934733786t², energy and combined gates NONWIN. Certified upper incumbent unchanged. [Evidence](../research/certified-Holstein-AP16-shifted-residual-six-vector/RESULT.md). Stop this fixed shift; no retune. Separate final constrained blend only.
