---
item: X-spin-chains-tfi-and-local-phonons
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: 2e14c342204fed7ac4148255093b8c90c0fb073c
system: Heisenberg/chain_12_P, chain_16_P, chain_20_O, chain_20_P, chain_24_P, chain_200_O and chain_200_P (chain_8_P control), 18 open TFI squares from certified-TFI18-open-fixed-product-uppers, and analytic dilute planar HEG2D
method: Positive exact sector witnesses with cyclic reduction and field thresholds, finite block tiling, entangled cluster variational transfer, and local force tests of the harmonic trace
prior: P8-BLIND-FP64, square16 Marshall proof, Spin114, TFI18 and POSITIVE-HESSIAN
baseline: Lower CSV blob 75e7d67a48e442b6d6acbee36d7c83c2dd1d1c4e and upper and analytic ledgers at 2e14c34
control: P8 prior bracket and six rounding words, direct all-mask inequalities, fixed Ising products and 3 by 3 direct amplitudes, exact Pauli cross-check, independent spectral trace and integral reviews
comparison: Seven stronger finite lowers and 25 stronger finite uppers. Five new binary32 and binary64 ground results. Matching asymptotic planar coefficient conditional on the Gaussian input.
retry: Test a finite Hessian moment inequality with explicit errors and a third circuit layer at 121 sites h=2.9. Keep the P8 control.
outcome: helped
evidence: certificate
evaluator: Exact integers and rationals, separate AI reviews and computational checks at cc3cd8757740b77642c9ea045df1e0c1ee450a2e, research verifier 70050a3a unused
artifacts: research/spin-phonon/README.md and research/ising-rotations/RESULT.md
branch: research-index
commit: cc3cd8757740b77642c9ea045df1e0c1ee450a2e
pr: none
---

[Claim](../claims/X-spin-chains-tfi-and-local-phonons.md) · [Frozen evidence](https://github.com/jjoshua2/open-problems/tree/cc3cd8757740b77642c9ea045df1e0c1ee450a2e/research/spin-phonon) · [Ising trials](https://github.com/jjoshua2/open-problems/tree/cc3cd8757740b77642c9ea045df1e0c1ee450a2e/research/ising-rotations)

At startup 74 commits separated de9865fb from 2e14c342. The earlier 55 planar gains had a separate audit. The later positive Hessian route had already strengthened the asymptotic lower coefficient to above 0.442. The current finite chart-free efforts address explicit local errors. The present trace proof instead takes the volume limit at each fixed polynomial degree. The concurrent sampled Ising claim concerns different states. The reservation at 1a76a8af preceded the searches. Three CPU hours combined budget. Linux CPU, exact checks as below, no sampler, GPU, official run or entry. Gain in the header counts leaderboard records. Total CPU across all workers was not metered.

| Attempt | Control and result | Cost or limitation |
|---|---|---|
| Unweighted chain filter | First 80-step warmup with 48/1024 subtraction failed to separate P24 half filling in 1,800 steps. Rebuilt with 190 steps and 95/1024. Every unweighted certificate passed by step 680. | [Reproducible generator](../research/spin-phonon/chains/README.md). Parameters affect proposals alone. |
| Independent row test | P8 matched the prior narrower polynomial enclosure. Expanded 454,583 representatives to 18,944,508 rows including auxiliary O10. All 106 sectors on six graphs resolve both precisions. [50 crossings](../research/spin-phonon/chains/fields.csv) have disjoint successive intervals. | [Audit](../research/spin-phonon/chains/audit/REVIEW.md). Complete fresh generation, audits and CSV comparison 72.83 seconds wall, 134.80 CPU seconds. |
| Transfer to 200 | Plain O20 cluster and tensor products beat old endpoints. Tapered local operator and nine exact filters strictly improve both again. P200 per-site interval [−0.44607304, −0.43931597], O200 [−0.44732304, −0.43931597] rounded out. | [Transfer](../research/spin-phonon/chains/audit/strong.txt), [field and state review](../research/spin-phonon/chains/audit/STATE-REVIEW.md). Intermediate fields for the 200-site chains remain open. |
| Open Ising | Two-stage circuit cuts widths by at least 79.23% on 18 graphs. [Independent integer Pauli contraction](../research/ising-rotations/PAULI-REVIEW.md) matches amplitude formulas. Strict separation from fully separable states extends along 13 field segments. | Independent replay 9.77 CPU seconds. [Proposal log](../research/ising-rotations/propose.log), [controls](../research/ising-rotations/controls.py), [bands](../research/ising-rotations/bands.csv). |
| Planar phonons | [Matrix descent and oscillator proof](../research/spin-phonon/phonons/THEOREM.md), [independent review](../research/spin-phonon/phonons/REVIEW.md). Both match the harmonic coefficient under the cited Gaussian comparison in the stated limits. Kinetic and excess potential split equally there. | No rebuild of the external Lean input, fixed-density long-range order, finite onset or new finite HEG rows. |
| Numerical enclosure | Discarded a preliminary RMS combination that could ignore cross terms from aliasing. The final argument adds tail and retained RMS errors. Integer FFT and [independent replay plus rational endpoint test](../research/spin-phonon/phonons/INTEGRATION-REVIEW.md) give strict (0.810214387, 0.817203419). | 1024 squared grid, independent replay 50.85 CPU seconds. Interval for the limit only. |
| Eligibility | [Archived comparison](../research/spin-phonon/screen.txt). All seven chain sources have exact tags. All 18 Ising witnesses lie above existing variational estimates. | No entry or PR. |

**Next tests.** Derive a quantitative finite version of the first two matrix moments before fitting higher polynomials. On Ising compare an added layer with separate edge parameters at 121 sites and h=2.9 under the same contraction-time budget. For 200 sites use the actual boundary-bond response of O20 in the filter cost, which is currently bounded by the two-spin norm. Test on the existing exact O20 and P24 controls before publishing any improvement.

[Reusable spin and rotation methods](../library/formulas/bipartite-fields-and-transfers.md) · [Matrix force formula](../library/formulas/clipped-matrix-phonon-trace.md) · [Replay code](../library/code/exact-spin-and-phonon-checks.md). The later [extremal-sector argument](../research/bipartite-cuts/RESULT.md) removes the earlier field limitation and the O200 lower seam cost.
