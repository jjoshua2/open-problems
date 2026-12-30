---
item: X-krylov-normalized-cubics
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: 43fa726ed2047da1985c59441a4f7fd530a3c8a9
system: Small full-vector method controls only, 4x4 spin and Ising, kagome 12, Hubbard two-leg ladders of lengths 4 to 6
method: Pointwise norm-divided cubic products of orthonormal Lanczos amplitudes with one intermediate Hamiltonian action
prior: E-219, E-321, E-344, E-345, E-134, F-242, X-retained-direction-large, X-hubbard-shell-sectors
baseline: Same real parent and target, optimal degree-two polynomial plus a tuned switched local-energy direction. Also compare pure polynomial and diagonal split.
control: passed full-vector energies on two starts, maximum total reference difference 1.51e-12. Three Hubbard targets agree with the archived parity solver within 1.24e-13.
comparison: Cubic minus switched K2 ranges from -0.001623323 to -0.000001989 per site on six transfer controls. Median 34.94% less remaining error. Deterministic full sums, no sampling SE on those energies.
retry: Compare the combined correction with diagonal, switch bank and K3 on a trained frustrated square at matched wall time, using separate pilot and fresh evaluation chains
outcome: mixed
evidence: research only
evaluator: V8 real FP64 sparse full-vector Rayleigh-Ritz solver and local evaluator at 82e6e4805b71620017cb285928592673acae9265
artifacts: https://github.com/jjoshua2/open-problems/tree/82e6e4805b71620017cb285928592673acae9265/research/krylov-normalized-cubics
branch: research/krylov-normalized-cubics
commit: 82e6e4805b71620017cb285928592673acae9265
pr: none
---

# A two-step nonlinear correction passes its primary test

[Claim](../claims/X-krylov-normalized-cubics.md) · [Method, limitations and next test](https://github.com/jjoshua2/open-problems/tree/82e6e4805b71620017cb285928592673acae9265/research/krylov-normalized-cubics) · [Per-site data](https://github.com/jjoshua2/open-problems/blob/82e6e4805b71620017cb285928592673acae9265/research/krylov-normalized-cubics/comparison.csv) · [Full totals and fitted examples](https://github.com/jjoshua2/open-problems/blob/82e6e4805b71620017cb285928592673acae9265/research/krylov-normalized-cubics/results.json) · [Local evaluator](https://github.com/jjoshua2/open-problems/blob/82e6e4805b71620017cb285928592673acae9265/research/krylov-normalized-cubics/local.cjs)

We used the signed local coordinates of the parent, its first Lanczos vector and its second. Products of three coordinates divided by their squared norm allow the mixture to vary by configuration. Two first-step nonlinear columns and their Hamiltonian images bring the maximum to 14. This reuses the depth-two neighborhood. The parent amplitude is never a denominator. The final state can still have zeros. Spatial symmetries realized by signed permutations can be inherited, but a singlet is not guaranteed.

**Conditions.** Frozen recipe and six-case gate in the claim. Full sums in each enumerated sector. No imported trial artifacts, verifier, production sampler, burn or chains. The target eigenvector was used only for diagnostics. See the linked solver for seeds, donors, sectors, the 14 case definitions and conditional draw protocol. The [separate archived parity checks](../research/hubbard-shell-sectors/data/parity_checks.csv) agree for the U=8 targets 4x2_PO_2_0, 6x2_PO_3_0 and 5x2_OO_4_0. The same ladder set had been used for earlier shell work. The transfer designation freezes the new rule on these examples and does not establish independence from the earlier studies.

| Check | Result |
|---|---|
| Calibration and stress, 4 each | 8 wins against switched K2. Only 2 against K3. The 2x4 determinant recovers some missing support but closes just 4.25% of the remaining gap. |
| Six transfer tests | 6 wins against switched K2, median 34.94% closure against a 10% threshold. Same win count against the larger switch bank. 3 wins against the diagonal basis, 2 against K3. Variance rose on J2=0.65 and Ising. |
| Conditional final fits | 8 independent seeds of 4096 iid draws per transfer system. 48/48 wins for the primary model under deterministic reevaluation. Exact pilot and exact proposal construction limit this test. |
| Exploratory diagonal plus cubic vs diagonal plus switch bank | 4 wins, 1 loss and 1 tie in the six transfers. Only 28/48 wins in the conditional fits. The open ladder split 4–4. The near-parent periodic ladder lost. |
| Row evaluation | 3901 checks across both variants, largest absolute mismatch below 5.9e-14. Two packaged replay cases and example checked in V8. |

**Execution record.** GitHub-only briefing at the recorded pre-claim tip. The shell failed to start. Header checks and scope searches ran through JavaScript and GitHub. No Python startup, triage CLI or Node shell execution is claimed. A stray driver token stopped the first reference-only loop after its first completed row. We retained that row and ran the remaining 13. No failed physical run or reselection. Runs used V8 in batches, CPU accounting and hardware unavailable. Reproduce with `node bench.cjs all > replay.json` and `node check.cjs replay.json` from the linked folder. Raw evidence includes each fit, both random starts, ranks, energies and variances. Files were read back from the work commit. The research pin update for gas checks does not affect this non-verifier test.

**Decision.** Try the combination on a trained frustrated square. Keep the split and deeper-polynomial controls. There is no large-system speed measurement, official record or proof of novelty. No entry, score or progress row changed.
