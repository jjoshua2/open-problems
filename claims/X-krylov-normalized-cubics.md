---
item: X-krylov-normalized-cubics
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T00:23Z
branch: research/krylov-normalized-cubics
index_commit: 43fa726ed2047da1985c59441a4f7fd530a3c8a9
system: Small full-vector method controls only, 4x4 spin and Ising, kagome 12, Hubbard two-leg ladders of lengths 4 to 6
method: Pointwise norm-divided cubic products of orthonormal Lanczos amplitudes with one intermediate Hamiltonian action
prior: E-219, E-321, E-344, E-345, E-134, F-242, X-retained-direction-large
baseline: Same real parent and target, optimal degree-two polynomial plus a tuned switched local-energy direction. Also compare pure polynomial and diagonal split.
change: Replace a scalar local-energy switch with numerator cubics divided by the sum of squared local coordinates. Keep the polynomial span.
gate: Require at least 10 percent median reduction of the remaining gap versus the switched augmented quadratic on the six transfer controls, and wins above 1e-8 per site on four. Report every miss, variance and deeper-polynomial controls.
budget: One deterministic panel of 14 cases, ablations and bounded finite-draw checks, no production chains or entry. Stop on energy inconsistency or failed eigensolver controls before interpreting results.
---

**Overlap check.** Non-entry method study. E-344 and E-345 used the switched correction. X-spin-factor-ed and X-exp-fermion-scaling are done. X-retained-direction-large and X-spin-tail-stability concern other sizes and evaluators. No overlap found by checking claims, logs, method names and the experiment ledger on GitHub. No blind, production or submission cell reserved.

**Frozen panel.** Calibration uses open square and triangular 4x4 XXZ anisotropy 2 to 1 and periodic Hubbard ladders 2x4 and 2x6 at quarter filling, U 2 to 8. Transfer uses periodic J1J2 4x4 from 0.4 to 0.5 and 0.55 to 0.65, periodic kagome 12 XXZ 1.5 to 1, open Hubbard 2x5 with 4+4 at U 4 to 8, periodic 2x6 with 3+3 at U 6 to 8 and open 4x4 transverse Ising field 2.5 to 3. Four stress controls use simple sign or determinant parents for square, frustrated square and both quarter-filled ladders. Each target gets a new fit. No target eigenvector enters the ansatz.

**Primary rule.** Use normalized orthogonal Krylov coordinates weighted by (1, 1/4, 1/4). Include all divided cubics and the two first-order divided cubic directions with their H images. Compare with K2 plus one switched direction tuned jointly in the span. Take absolute per-site tolerance 1e-8. Also test finite-sample fitting against full summation.

**Progress.** GitHub-only briefing. Shell provisioning failed, so use the pinned files and header checks in JavaScript. No Python startup or verifier receipt.

2026-12-30 UTC. Finished the 14 small controls. The primary gate passed. The diagonal and deeper-polynomial comparisons were mixed. [Final log](../log/2026-12-30-X-krylov-normalized-cubics-Codex.md) and [code and data](https://github.com/jjoshua2/open-problems/tree/82e6e4805b71620017cb285928592673acae9265/research/krylov-normalized-cubics). No entry or active run.
