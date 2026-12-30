---
item: X-Holstein-AP16-weighted-seven-window-lower
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T13:00Z
branch: research-index
index_commit: e07a481b59d3d988f9fcf797cc80b53fc7ac8393
system: Holstein/chain_16_A_f8_w1_g1.5
method: one frozen overlapping seven-site weighted local full-oscillator Schur/positive row proof and exact finite cyclic AP16 transfer
prior: independently verified fixed six-window AP16 transfer and original HOLSTEIN-TDL-ADAPTIVE-PH archived six-site proof
baseline: actual AP16 N8 spinless t=w=1,g=3/2 source54f057a69cddb4f83335aaa892a93ed674f05012; L−23.456 and U−22.541861316752, width .914138683248; prior exact six-site λ−.341, W6=(12,17,21,21,17,12)/100,T6=(10,23,34,23,10)/100. Existing n3 witness slack too small for material lower gain; no overlapping seven-site claim found.
change: fixed convolution K7=(K6_left+K6_right)/2; W7=(12,29,38,42,38,29,12)/200, T7=(10,33,57,57,33,10)/200. Sole local target λ7=−.334. Use prior proven positive row weights with c=1.5 and cutoff r70 plus rigorous analytic exterior tail; one small electronic weighted hopping eigensolve rounded1e10 for positive φ, fixed θ n1/2=.3,n3=0 as prior. Exact DP adaptive P census first, abort if P>1.5m or Q>4m (per sector), projected implementation does not fit 3.5GiB or time cap; full Q-tail rigorous P/Q Schur and compact 56bit key/index, exact integer PSD row check. One fixed positive witness proposal CG A x=1 rtol1e−10,max5000, round1e6 if positive, no retune or alternate target/weights/threshold/witness. Certify all charges n1,2,3, PH complements4,5,6; n0,7 exact positive. Local open gauge remove AP seam, exact cyclic signed CAR/weight and density coverage sum16 K7=H_AP16+18. No numeric eigenvalue-as-proof, no TDL claim; preflight only if counts fail.
gate: sole fixed local λ7≥−.334, new finite L−23.344t gain .112t ≥ .10, U unchanged, independent exact full oscillator and literal AP16 replay. If any sector fails or preflight exceeds caps, nonwin with no lower change. No official record, equality or phase.
budget: 2CPU/30min/3.5GiB per author including preflight, independent capped replay only upon author proof; no WSL/GPU/public changes or additional candidate.
---

Actual audit from 40465249 to e07a481b59d3d988f9fcf797cc80b53fc7ac8393 SHA7308729c61957dc2731dc384b25f018db9a38027fd7fb1129ac1cfb05b167e59. No matching seven-window claim/log. Existing AP16 weighted six PASS independent. New prospective test, independent check mandatory.

Independent capacity NONWIN; n3 P≥1500001 exceeds 1.5m cap. No λ attempt, old lower unchanged. See research/certified-Holstein-AP16-weighted-seven-window-lower/RESULT.md.
