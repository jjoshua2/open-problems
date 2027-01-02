# Certified two literal contracted S14 atomic upper refinements

Both independent original native runs and their full independent actual readbacks PASS. The lower registry and the paired-instance count do not change. Two fixed admissible trial states provide materially tighter variational ground-energy upper bounds in the literal named all-electron projected aug-cc-pCV5Z basis.

| Atom | Prior upper (Ha) | New certified upper (Ha) | Improvement (Ha) | Ground-energy bracket width reduction |
| --- | ---: | ---: | ---: | ---: |
| Atom/Be_q0_s0_augccpcv5z | -11.790534785 | -14.573012038 | 2.782477253 | 79.28% |
| Atom/Li_q0_s1_augccpcv5z | -6.006354812 | -7.432722635 | 1.426367823 | 79.39% |


The fixed columns are the first two literal S14 contractions, preserving all signed coefficients and the shared 14 exponents. Their exact basis membership is verified against the pinned pre-paper named augmented and parent CV/V basis and segmented PySCF parent span (with historical combined-input reproduction explicitly not claimed). Both normalized same-center Slater determinants occupy the literal requested spin sectors. No decontraction, orbital fit, or post-hoc optimization.

Lane A performs normalized primitive two-index pairing and the complete signed Gram–Wick expectation using 105 unique primitive pairs and 5,565 unique symmetry-reduced primitive ERI kernels. Lane B independently evaluates an unnormalized full ordered 38,416-term quartet contraction with occupied-spin orthogonalization, exact signed interval contributions, and complete counts. Both use 256-bit directed arithmetic. Independent readback used a separate higher-precision directed calculation for both synthetic full maximum-shape controls and both targets (all 26 compound control groups and exact original-clock/custody receipts). The upper ticks agree exactly; the common total-energy hull width is below 4.12e-69 Ha before conservative outward 1e-9 Ha rounding. This is numerical precision of the chosen determinant’s expectation, not exact ground energy or physical modeling accuracy.

Native CPU times: A 3.804268 s and B 7.053522 s. These do not include source development and independent reviews. No resource cap or original time limit was relaxed.

- [Exact comparison table](COMPARE.json) and [independent cross-review](CROSS-REVIEW.md)
- [Independent B actual review](INDEPENDENT-REVIEW.md); A actual review and signed prior-review admission are in the archive.
- [Independent A audit](LaneA-independent-actual-audit-v3.py) and [recorded stdout](LaneA-independent-actual-audit-v3.log)
- [Independent B audit](LaneB-independent-actual-audit-v2.py) and [recorded stdout](LaneB-independent-actual-audit-v2.log)
- [Exact independent cross-readback source](cross-independent-readback.py); its stdout is the comparison table.
- [A antecedent static review](LaneA-antecedent-core-review.md) and [B antecedent static review](LaneB-antecedent-core-review.md); narrow corrected source/activation reviews are in the archive.
- [Reproducible evidence archive](REPRODUCIBLE-EVIDENCE.tar.gz), SHA-256 `4f5e0dac8c046d8e088d7be0a48e16142a1e6156f297ae205ac84a176d345df9`, contains exact producer sources, basis/source twins, complete signed raw numerical proofs, original authority/clock and native monitor receipts, static/activation proofs, and immutable stage seals.
- [SHA-256 checksums](SHA256SUMS)

These are research-only certified finite model upper refinements, not accepted sampled QMBL leaderboard records, not a continuum ground equality or phase/sector exclusion.
