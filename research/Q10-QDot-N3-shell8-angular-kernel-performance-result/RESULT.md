# Exact modular angular-kernel timing: prospective PASS

The archived QDot2D N=3 shell-8 |L|=2 exchange-odd/reflection-even structural constraint matrix was extracted independently from the old source's structural definitions and a separate Hermite recurrence. The canonical integer matrices matched byte for byte (70 rows, 40 columns, 792 nonzero entries; SHA-256 a56070646256c0a2bafc7eb222229fb3ad6680558eddbb6250ad26cddf3434e7).

The exact kernel has rank 28 and nullity 12. Independent checking established all 840 integer residuals vanish, all free-coordinate normalization entries agree, and the recorded 28×28 pivot minor has nonzero exact determinant. All 21 timed results have the same canonical kernel and exact independent certificate. This is a structural reduction algorithm, not a ground-state or energy certificate.

| Exact method, including independent certificate and canonicalization | Median wall time | Modular speedup |
|---|---:|---:|
| Fraction RREF | 432.816 ms | 4.485× |
| gcd-reduced integer echelon | 178.325 ms | 1.848× |
| modular proposal, rational reconstruction, exact rank and integer residual | 96.511 ms | — |

The modular method wins all seven paired timings against both baselines, passing the preregistered ≤0.8 median ratio and ≥5/7 wins. The first fixed prime suffices for each modular run; prime setup of 12.457 ms is reported separately, as preregistered. The original independent extraction clocks were 15 seconds; native-zero and actual manifest/matrix/process closure occurred within them. The complete benchmark fit its original 60-second one-CPU limit with native zero, no residue and all cap gates. No reroll, altered prime roster, or target sizing occurred.

[Independent terminal review](INDEPENDENT-TERMINAL-REVIEW.md) provides the exact recorded timing rows, proof, hashes and clock receipts. [Preregistered design](../Q10-QDot-N3-shell8-angular-kernel-performance-design/DESIGN.md). The [reproducible evidence archive](evidence.tar.gz) contains all three source/receipt stages and raw native checkpoints, exact matrix and actual timing output, and separate public SHA256SUMS. Archive SHA-256 7fab92257b2c9ac895b49db56c9cdb636329a94c1ad95419bac22f7158261bf8 (93,988 bytes; 107 members). Two duplicate source-review metadata files have private note-location prefixes redacted; original and public hashes are explicitly listed in REDACTIONS.tsv. Numerical data, native receipts and original manifests are otherwise unmodified; the public checksum list covers the distributed bytes. The original prelock hash necessarily references the original metadata rather than its redaction.

This establishes a real, reproducible speedup for one existing archived symmetry constraint, rather than general production or end-to-end physics speed. The next use is to apply the exact residual/rank route prospectively to other relevant angular constraints and separately measure end-to-end solver speed, especially rational-kernel cases. No bound, state identity, registry endpoint or leaderboard submission changed.
