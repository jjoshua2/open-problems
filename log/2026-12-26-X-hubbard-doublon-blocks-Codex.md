---
item: X-hubbard-doublon-blocks
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: none
date: 2026-12-26
system: Hubbard 3x3, 4x3 and 4x4, 40 geometries at U=2,6,11,20
outcome: helped
evidence: research only
branch: research-index
commit: be4cf7505ad063faef176218474d6100873bc73d
pr: none
---

## Test and result

[160 controls](../research/hubbard-response-edges/BLOCKS.md) · [spin-shell formula](../library/formulas/hubbard-shell-sectors.md) · [code](../library/code/hubbard-spin-certificates.md) · [error fit](../library/formulas/hubbard-spin-error-floor.md).

Freeze variational energies, then solve from independent starts. Relative to .005888 mean error per site for the two-step spin scan, complete spin shells split by doublon count reduced the error to .002486 at two hops and .000864 at three. The largest reference residual was 3.62e-11 total. The basis is larger, but the projected hopping matrix can be reused across U. In a separate 72-case comparison a fourth hop won 68 times against adding the next kinetic shell.

## Where to spend more work

An [integer spin-2 trial](../research/hubbard-response-edges/RIVAL.md) beats the zero-residual spin-3 state on 4×3 PP at diagonal hopping −.35 and U = 6 by at least .00040243/site. A fourth hop on the challenger reverses the ranking. Error fitting is retrospective. The depth-eight stress test failed orthogonality and was excluded. The exact integer check uses a depth-six witness. This finite solver still stores full-space vectors. No large-cell bound, entry or PR change.
