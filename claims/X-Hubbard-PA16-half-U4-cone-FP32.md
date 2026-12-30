---
item: X-Hubbard-PA16-half-U4-cone-FP32
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T11:48Z
branch: research-index
index_commit: 56ec7b2f83d7164ad4a7216ebe920a825b8bac1c
system: Hubbard/square_16_PA_8_4
method: fixed attractive spin-reflection cone resolvent to identity, full exact matrix residual and all-block positive certificate at U4
prior: X-Hubbard-PA16-half-U2-cone-FP32; X-Hubbard-PA16-half-U4-fixed-ground-trial independently checked
baseline: actual signed PA16 fixed8+8 U4 source0b027f71a78ab2518f57c9f288c2ea819d4d8966. U−14.593498920956t, exact variance≤4.3533203e−17, residual norm≤6.598e−9; q SHAe9a59e165845f72ac74e4421a402c184ff1cdeba38ee8d66b3e258bab1ce41fc. L−18.132965455808t. Down-PH Hrep=Hattr+32.
change: one fixed ell=−46.593499020956t (rep lower target U−1e-7), reuse sole frozen U4 160-step tridiagonal ab.bin SHA708463596ab93ca30723e60f65f8841445395cbdbda8834588aa0cd7369cbf99, solve (T160−ell)c=√12870 e1 fixed 80-digit then float64 coefficients, identical 159-matvec replay. Convert unnormalized C to exact signed dyadic 2^-24 grid ties away zero, prelock overflow guards. Full exact Frobenius squared norm ||(A−ell)C−I||²<1 using complete signed spatial orbit, exact rational ell, no projected residual. Check exact symmetry and C positive in all25 same matrix-unit irrep blocks (same selected bases), exact directed SPD fixed margin/factor rounding same U2 method. Stop at first failed gate; no target/solver/candidate scan. Prelock factor and resource bounds.
gate: full nonzero C PSD and full R=(A−ell)C≻0 (exact Frobenius residual <1); rigorous lower ell+32=−14.593499020956t via strict positive ground overlap and exact H self-adjointness, width 1e-7t if independently verified. No lower from tiny Ritz residual/numerical Cholesky alone. Preserve scoped failure if either gate fails.
budget: 2CPU/30min/3GiB maximum; preflight memory with other jobs, no full dense C/R. No WSL/GPU or public submission; independent proof mandatory.
---

Archive and actual audit 02df0566b9d13488652f8aad0f9a4366127327856a12e993dc54db868d297ffc clean. Prior U4 trial author and independently exact repulsive moments all165636900 physical amplitudes. No matching open U4 claim.

**Done:** full independent exact residual/all25 block positivity PASS, [−14.593499020956,−14.593498920956]t width1e−7; unique FP32. No official acceptance.
