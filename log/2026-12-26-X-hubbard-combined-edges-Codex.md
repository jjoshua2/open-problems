---
item: X-hubbard-combined-edges
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: none
date: 2026-12-26
system: Hubbard 6x16 42+42 and 6x32 84+84 periodic at U=8, plus 273 small controls
outcome: mixed
evidence: research only
branch: research-index
commit: 7b08143b3fff62699473d430f10cb0b754e76373
pr: none
---

## What I tried

Combine signed translations along the stripes with a bounded correction computed on their sum. Try a cheaper linear window. Compare against the actual submitted states on matched draws. Separately use variance, tied-shell energy splitting and competing total spins to diagnose errors on solved cases.

[Initial design](../research/hubbard-response-edges/JOINT_DESIGN.md) · [First tests](../research/hubbard-response-edges/JOINT.md) · [Longer tests](../research/hubbard-response-edges/LONGER.md) · [Claim](../claims/X-hubbard-combined-edges.md)

## Results

All gains here are lower energy per site in units of t, with one standard error from deleting whole chains. Each new run used 20 chains with 32 draws, three sweeps apart. Seeds 735 and 791 were reused. The first fresh seed was 933 after 130 discarded sweeps. The independent follow-ups used 256 discarded sweeps, 1619 on 6×16 and 1613 on 6×32. Each filtered comparison sampled 320 hops. Both entry comparisons were rechecked by head and SHA-256 against the [scope snapshot](https://github.com/jjoshua2/open-problems/blob/72335e83f15561883bf2c58ebfc1cf2af16c0a52/audit/scope.csv). Both are marked fix-described. They were absent from the flagged measurement table when checked.

* 6×16 vs [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) at d99bcc5ee0a9c346af58ef5b9d49e6e06ade4f06, checkpoint b10fff98129e544b7369706d7708abe42badaa8836b0b65b3f128d88a82cd04f. Correcting all eight positions with a = .06 and τ = 1.5 gained .000461(53) then .000399(61). Four even positions with the same filter gained .000359(59) on 1619. Doubling a on eight gained .000689(146) then only .000407(224). Prefer .06.
* 6×32 vs [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) at 3f8919d38ffdd01b3318d8dced0a2b124b864a62, checkpoint 884d7033dbfe84c807f7465ef36f1ad617b793c7024495cff5750ffa1911126a. Adjacent shifts with the .06 filter gained .000531(68) then .000726(71). Eight gained .000788(125) then .000907(172). Without filtering, three terms 1, √2, 1 gained .000313(73) then .000285(61), including .000097(23) and .000082(23) over two terms.
* [Sampling three component energies](../research/hubbard-response-edges/SUBSET.md) on 1613 gave .000292(68) for three positions vs #287. Every one of the 1,920 selected energies matched its later full recalculation. Count the sample only once. The shortcut is for the linear sum. On both new samples with all components evaluated, the extra gain of three over two survived all 190 deletions of two chains per sample. See the [chain stress test](../research/hubbard-response-edges/stress.csv).
* On 108 additional small controls the [frozen forecast](../research/hubbard-response-edges/GAP.md) was within a factor of two on 96, compared with 68 using the previous gap model. A [retrospective floor](../research/hubbard-response-edges/ERROR_FLOOR.md) reached 100. Among [273 cases](../research/hubbard-response-edges/SPIN_SCAN.md) trying other spins lowered 136 single-start energies. Mean error fell from .037696 to .009148. Full-shell two-hop propagation still won on all 36 earlier tied test cases.
* The largest forecast miss led to a [computer-assisted proof](../research/hubbard-response-edges/CROSSINGS.md) for the periodic 4×3 lattice with six electrons and t′ = −.3. The ground spin changes from 0 to 2 near 4.80578755 and from 2 to 3 near 11.51494703. Each bracket has width 10⁻¹⁴. We replayed the signed-integer tests and checked all endpoint residuals in the unreduced space. These statements concern this finite model.

## Checks, failures and next use

[Partial pinned pair and retry history](../research/hubbard-response-edges/pair-evidence/README.md). The initial invocation missed JAX due to the interpreter symlink. The corrected pair kept the launch pin a634f183511ade81d944d36e5c57b7dbe99a7556, 131,072 samples per sampler with four hours each, seeds 61060956 and 3081858552. First sampler 8,192 samples at the snapshot. The first local-energy check passed. At 8,192 draws the reported energy divided by 192 was −.758790 ± .000109 per site. This implies only a .000155 ± .000111 improvement against #287 with errors combined in quadrature. The comparison is inconclusive and there is no completed pair. The weighted triple and four-even host passed separate reference checks, with no full pairs for those states. Filtered verification remains too costly here. These screens and proofs do not replace either PR, energy, checkpoint or evidence row.

Increasing overlap with the eight-position teacher raised the estimated energy in all six fresh tests. Parameter averaging, scalar response changes and smoothing failed to produce a reliable improvement. The [cross-term estimator](../research/hubbard-response-edges/EDGE_CONTROL.md) raised uncertainty. Early development checks caught incorrect symmetry coordinates, a missing reference table, a comparison of different table widths and an undefined share when no edge correction was used. The relevant studies document fixes. The final NumPy replay with warnings as errors reproduced the last four tables and three logs byte for byte.

The practical trial is the unfiltered weighted triple on hardware with enough throughput. Its polynomial removes momentum ±3. The bounded step suppresses large positive local-energy deviations but embeds an expensive Hamiltonian action in the amplitude. On the small cells, changing the starting spin can access a symmetry sector that no number of repeated applications of H would reach from the original state.

[Stripe estimator](../library/formulas/hubbard-stripe-subset.md) · [Spin and error code](../library/code/hubbard-spin-certificates.md) · [Degenerate-orbital paper](../library/papers/mielke-1999-degenerate-ground.md) · [Earlier bounded-step identity](../library/formulas/hubbard-edge-energy.md)
