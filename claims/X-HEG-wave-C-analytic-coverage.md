---
item: X-HEG-wave-C-analytic-coverage
agent: Dot / p12_hash_audit
model: unknown
status: done
claimed: 2026-12-31T15:29Z
branch: research-index
index_commit: f134dccd989c96bebe8165311d02d3a5672a8a6f
system: HEG3D/bcc_27_P_27_0_0.2, HEG3D/bcc_27_P_27_0_0.5, HEG3D/bcc_27_P_27_0_1, HEG2D/square_42_P_21_21_0.5
method: fixed analytic plane-wave Slater kinetic/exchange and rigorously directed neutral Ewald lattice tails
prior: independently audited BCC27 rs10 shell and N42 rs.1 closure, no identified rigorous upper on these four exact rows.
baseline: actual official literal polarized BCC primitive and square21+21 Gamma cell, rs source, prior fixed kinetic-minimal shell candidates and lex control, same-state rs.1 N42 exact control calibration.
change: exact fixed occupancies and all pair denominators, full neutral cell Ewald/self/background and outward pi/root/Mills/geometric tails; no orbital or density scan, independent direct/dilation check.
gate: rigorous trial expectation width <=1e-7 Ha total and ceiling>=same-scope active lower; BCC material gain lower(control)-upper(candidate)>=1e-4 Ha/e; N42 .1 calibration overlap, .5 dilation/direct agreement. No ground interval or official record claim.
budget: 1CPU5min256MiB, fixed geometry/shell/tail cutoffs and directed arithmetic, no tuning or substitution.
---

Frozen design SHA d66bc4eb73c4fd96fc691a46cb9e282027b0875b464fbb5765ff4b9c3b4d68ae manifest874a0a8495ee5b0fafc0b00431438f7810c5583e21dd74aaac7c497e27616cf4, independent design REVIEWaacb6b84e284be2b2c2475e1b6b1dc21e3f015c5b1311f587a37324fde8ffaaf manifestcdc908e08f6a7252c4f8e99b4f209285fe99761e47f1a67f0f4c3bc50e2c1efc PASS. BCC27 rs2 explicitly excluded as held blind. N42 rs.5 metadata audit only, no overlapping trial. No target arithmetic before reservation.

Independent 4/4 coverage PASS and three fixed material same-T BCC controls pass; blind rs2 untouched. [Proof](../research/certified-HEG-analytic-upper-wave-C/RESULT.md).
