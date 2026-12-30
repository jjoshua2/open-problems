---
item: X-Holstein-AP16-seven-window-n3-two-hop-boundary-buffer
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T16:49Z
branch: research-index
index_commit: 4f50290ed11a482f55cb0607fc46438d39ceeab5
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed two-hop buffer of all 56 exact original-bound failing physical keys, no adaptive scan
prior: direct F6563, first one-hop F388, second F56 independently verified; no full-domain lower improvement yet
baseline: actual source54f057a69cddb4f83335aaa892a93ed674f05012, unchanged lambda−.334, chi, forcing. Existing rigorous AP16 [−23.456,−22.554910313674]t. Second author f855535ae99bac69eac16b9cd04bfde80dcfed92fd05aadefccee95c6e72a855, witness394826766f443977df3d05ddb8181449ad1fb79a5e0ff792e40b2634937d7434, independent dc56abaa4c5d74bcf4b2d4a2398bf39330bab00400c4558a0b48ca5b875d673d, exact F3 keys2ac0ad28717914aed80d180a48468f7db6c6118401b441e3f26db400702f7cae. Design9dd77146a69af3f251bb439c3950a44620b5ef40f8e9d7f5f7191f5e3c648150. No new census/candidate before reservation.
change: reconstruct all F3 exact original margins, S'''=S''∪F3∪N(F3)∪N(N(F3)), literal complete physical graph deg≤12, add≤8120, S'''≤4567964,T'''≤6183509, no clipping neighbor occupancy80. Same uncentered stoquastic physical K, fixed x0 CG and m rounding, all exact S/T rows and infinite baseline. Independent literal reconstruction plus seam/PH/window coverage. No threshold, lambda, solver or recursive expansion.
gate: if full independent PASS, local n3 plus prior n1/n2 and PH/finite AP seam yield L−23.344t, gain.112t. Otherwise scoped nonwin, no new lower or proof of failure of lambda.
budget: 2CPU/30min/3.5GiB hard; aggregate available≥512MiB; independent replay mandatory, no GPU/WSL/public evaluation.
---

Actual preclaim audit ca62646b5062edf2cb3eb542a992eed232a2f2c6ff185126a456e836aa874db1 clean, AP16 not untouched or QDot-overlapping. Prior independently closed in same commit. User authorized ~2h work and logging. No scored candidate yet.

Independent finite PASS, infinite NONWIN, all18 strict negative boundary rows. [Result](../research/holstein-AP16-seven-n3-two-hop-boundary-nonwin/RESULT.md). No change to global bound.
