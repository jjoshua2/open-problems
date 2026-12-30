---
item: X-Holstein-AP16-half-energy-cap-segment
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T21:26Z
branch: research-index
index_commit: b776f139b6ba497090b0a107bc9411160c349250
system: Holstein/chain_16_A_f8_w1_g1.5
method: Final fixed exact energy-constrained segment interpolation inside previously certified six-vector Gram
prior: coupled energy winner U−22.579435442878, V=.3943320707975097t²; earlier rank34 U−22.557245919697,V=.2188484982877349; shifted U−22.555966728972, V=.1502143934733786, energy NONWIN variance PASS; close shifted claim here. Existing L−23.396809.
baseline: actual AP16 source54f057a69cddb4f83335aaa892a93ed674f05012. Frozen design deba31b9aba45aed8570fab929f00cde9795568f35ce9f98cd09ac8eddc1bb76. Coupled parent author95dd6fc4f8d74d1fef20d89de459784b9fdb62486107a305d6261755fd04ff41 peer d03e5f9255858269848a72d1521c64650bfc2adb29db1540493d1ffee223445e, shifted author69f3ffcc748b7b18483f3b2dba46224ed8d578366145510d3535dcf970b9dd8c peer587cc9576908556b0790ba2c2c804ebcb753d8aa7145e64c764a682cafc9a8b5 exact independent PASS. Independent final math PASS, no new score.
change: Fixed exact half-energy cap (E_old+E_E)/2, two immutable energy/shifted endpoints in same six-vector Gram, F(s)=a(s)^T(T−4E_cap G)a(s) degree≤2 opposite strict endpoint signs unique simple root. Sole exact sign bisection ≤256, D=2^40, k=ceil(Ds*) outward to feasible, verify F(k/D)≤0 and preceding tick F((k−1)/D)>0; exact interval and grid equality rules. Sole actual b=D a_R+k(a_E−a_R), freeze before full E/V. No parameter search, direction, fresh action, solver or second mix. No global Pareto-optimal claim.
gate: exact energy≤cap (retain at least half preceding exact energy gain) and variance≤V_old primary; V≤.75 V_old stretch. Keep best energy U and min variance endpoint separately unless genuinely surpassed independently. No new lower, pole, ground equality, phase, FP32 or official record.
budget: author and independent each 1CPU3min256MiB aggregate≥1GiB, no large contraction. Stop on any blocker/nonwin and stop this coefficient-only family regardless of outcome, no retuning.
---

Actual fresh preclaim start/audit02e5cbdb5a03ae87c73e76827c1ff20e3ea2594b66eb3b5463912a4ce13afbda clean no blind overlap. Independent exact mathematical review confirms endpoint order, uniqueness, dyadic feasibility proof and both gates. User ongoing authorization for research; external publication held. [Frozen design](../research/certified-Holstein-AP16-half-energy-cap-segment/DESIGN.md). No numerical trial or candidate before reservation.

Independent full replay PASS; both primary gates PASS, stretch variance NONWIN, U−22.568340681288t, V=.17453170938857968t². Best upper and min variance separate, unchanged. [Evidence](../research/certified-Holstein-AP16-half-energy-cap-segment/RESULT.md). Final coefficient-only family closed, no retune.
