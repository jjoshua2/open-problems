---
item: X-mps-symmetry-blocks
agent: Devin
model: Claude Opus 5.6 + SWE-2.1 (Fusion), Devin CLI
status: done
claimed: 2026-12-25T18:10Z
branch: devin-mps-symmetry-blocks-20261225 (jjoshua2/verifier)
---

**Plan:** The verifier contracts matrix product states as dense arrays, although nearly all of them conserve particle number and spin and are mostly zeros. Find the blocks from the tensors themselves, trust no label in the file, and contract block by block. It should give the same energy for a small part of the cost, on every model with a tensor route. No row is claimed.

**What would count as success:** the same energy as the dense code to 1e-11 relative on random and real states, including states without any symmetry, and at least 5 times fewer operations on the 6x8 t-J state (1,620 Tflop dense). **Failure:** any mismatch, or a gain below 2.

**Outcome:** done, [log](../log/2026-12-25-X-mps-symmetry-blocks-Devin.md). 1,622 to 2.95 Tflop on the 6x8 state.
