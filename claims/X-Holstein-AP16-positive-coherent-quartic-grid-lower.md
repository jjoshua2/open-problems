---
item: X-Holstein-AP16-positive-coherent-quartic-grid-lower
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T21:00Z
branch: research-index
index_commit: 772aeb4bee2d018f97693adb1a7dd8642eb9146c
system: Holstein/chain_16_A_f8_w1_g1.5
method: Positive compact coherent functional, combining existing NN Gaussian and new common nearest-neighbor quartic drift; exact full-cube lower bound and fixed 17-label cyclic DP
prior: independently verified fine-grid lower −23.428630t, upper −22.557245919697t. Same witness h1/8 result only, no quartic test. Credit Titov compact positive theorem and prior exact separable proof.
baseline: Actual AP16 source54f057a69cddb4f83335aaa892a93ed674f05012; fine author d7a684408d6d126d395d0af89cae9a2ba59ebaa54fe6c9d8977fdabb59ed7b90, peer d403eac44e08dc158032aac366d82dfe6a88632bce410dcdadcf266b4ecceee0. Fixed design manifest8ebdd0e3276d8e271a756838acb0bea26a46edf85d2f23692985309edc2ffdad. Independent math-only PASS, no extended score.
change: Fixed alpha=1/8,beta=2log(35/32),delta=1/32, gamma=−1/32; common all-bond quartic. Exactly80 shifted32 updates from ones, sole frozen integer q normalization 1e12 ties-away. Fixed h1/8, exact 33 squared directed factors, all289 quartic and NN pair factors, 257 rep complete cyclic DP, all12870 literal CAR masks and109824 edges. Combined interpolation loss17/1024; full infinite oscillator positivity, not finite cutoff. No scans.
gate: Primary rigorous L≥−23.4t, secondary strict L>−23.428630t. Independently check before promotion; otherwise log nonwin; no alternative gamma, grid or q.
budget: 2CPU15min1.5GiB each author and peer, aggregate≥1GiB; estimated <200MiB, 1.62B compiled numeric max-add proposals and 20.2M integer checker transitions. One fixed candidate only.
---

Actual preclaim fresh start / audit SHA256 3fb2ba3622d8e1cf73a7aed3e3e245322459b586889adc9e1f225c3be9c7a56d; no changed claims or blind-row overlaps for AP16; user authorized continued combined research, public proposal held. Independent review passed full H theorem, drift, second derivative, interpolation, monotonic shift, DP, gates and feasibility. [Frozen design](../research/certified-Holstein-AP16-positive-coherent-quartic-grid-lower/DESIGN.md). No numerical candidate or score before this reservation.

Independent exact replay PASS; both improvement gates NONWIN. Full proof of weaker −25.066633t, incumbent remains −23.428630t. [Evidence](../research/certified-Holstein-AP16-positive-coherent-quartic-grid-lower/RESULT.md). Stop this fixed family.
