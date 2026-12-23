---
title: How two verifier runs become one entry
origin: standard
source: 
models: all
status: checked
checked_how: Claude 2026-12-23: read in op_verify.py, function combine
code: verifier-gates-and-decision
experiments: E-137, E-138
added: 2026-12-23, Claude
---

$$
E=\frac{E_1/\sigma_1^2+E_2/\sigma_2^2}{1/\sigma_1^2+1/\sigma_2^2},\qquad \sigma=\left(\sigma_1^{-2}+\sigma_2^{-2}\right)^{-1/2},\qquad
\frac{|E_1-E_2|}{\sqrt{\sigma_1^2+\sigma_2^2}}\leq2.5
$$

$$
\text{new record:}\quad E_{target}-E>2\sqrt{\sigma^2+\sigma_{target}^2}
$$

**Symbols:** energies per site. The target is the best **variational** row, or the exact one. Projected and extrapolated rows are never the target.

**Verified** needs all of: same state hash, different seeds, both runs qualified, agreement within 2.5, and not more than 3 standard errors below an exact row.

**Claim ready** needs more only when the energy lies below a projected or extrapolated row: one run must be made with `--second` (other sampler, other local-energy code).

**Two traps:**

- A cell with an exact row never gives a record. That holds for our two 8-site Ising entries.
- MPS runs carry no first or second label, so an MPS energy **below** a projected row can never read claim ready. None of ours is there today. At 11x11, h 3 the projected row is -383.82652 and ours is -383.82539, so a larger bond dimension could walk into it.

**Exact states** (error 0): the two energies must agree to 1e-11 relative.

**In the code:** [combine](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/op_verify.py#L109-L178), [target](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/instance.py#L283-L287).
