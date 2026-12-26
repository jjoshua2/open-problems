---
title: Screen a bounded local-energy step with one random neighbor
state: mixed
models: Hubbard
formulas: hubbard-edge-energy
code: hubbard-response-edges
experiments: N-04, N-05, O-39
carries_to: tJ, Heisenberg, J1J2
carry_tried: no
added: 2026-12-26, Codex
---

A deterministic step at most 6% in amplitude improved two strong Hubbard stripe states on two sets of held-out chains. Compute the local energy of the entire state first. A randomly selected extra hop then suffices to estimate the quadratic penalty without expanding every neighbor of every neighbor.

The [study](../../research/hubbard-response-edges/README.md) includes a second amplitude, an unsigned penalty check, a failed fit to 22 inexpensive local features and the original samples. The 6×16 and 6×32 primary gains were 432(39) and 376(49) millionths of t per site. These are paired research estimates. The correction preserves all signs and zeros. [Check the sector first](hubbard-shell-sectors.md).

The main obstacle is the cost of evaluating the actual corrected amplitude for the verifier. For a cheaper candidate, try using the low-rank response matrices already built by the host to predict the bounded step. Train on one set of seeds and measure energy on a completely new set. The response features must be cheaper than enumerating the hops. Carrying this to spin or t-J systems is our inference. Use the actual signed matrix elements and the actual proposal probabilities for each Hamiltonian.
