---
item: X-Hubbard-PA16-half-U2-cone-FP32
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T11:28Z
branch: research-index
index_commit: 1d89c739bbfb1633648d00b2a206ccad185633cf
system: Hubbard/square_16_PA_8_2
method: fixed attractive spin-reflection cone resolvent to identity, full exact matrix residual and all-block positive certificate
prior: X-Hubbard-PA16-half-U2-rigorous-precision-feasibility; X-Hubbard-PA16-half-U2-fixed-ground-trial independently checked
baseline: actual signed PA16 fixed8+8 U2 source918e620ef279f9c5d1e0cc28f5a4460697eb73c7. U−20.112711434276t, exact variance≤2.807846e−18, residual norm≤1.676e−9; q SHA46ac63d086e11c594b5b9a1147c4c071fc3656d348890f01cf95bfae381f9600. L−22.386488183696t. Down-PH Hrep=Hattr+16.
change: one fixed ell=−36.112711534276t (rep lower target U−1e-7), reuse sole frozen 160-step tridiagonal recurrence ab.bin SHA2ceaecb727ee67c54e507550415c4648599c7ee89cb9195e78a43900bb525091, solve (T160−ell)c=√12870 e1 with fixed 80-digit arithmetic then round coefficients to float64 for one identical 159-matvec replay. Convert unnormalized C to exact signed dyadic 2^-24 coefficient grid ties away zero, overflow guards. Full exact Frobenius squared norm ||(A−ell)C−I||²<1 using complete signed spatial orbit, exact rational ell, no projected residual. Check exact symmetry and C positive in all25 matrix-unit irrep blocks (same prior exact selected bases), rigorous exact/directed SPD check with prelocked method/rounding margin and complete Gram/congruence. Stop at first failed gate; no target/solver/candidate scan. Prelock exact factor and resource bounds before calculation. 
gate: full nonzero C PSD and full R=(A−ell)C≻0 (exact Frobenius residual <1); rigorous lower ell+16=−20.112711534276t via strict positive ground overlap and exact H self-adjointness, giving width exactly1e-7t if independently verified. No proof solely from small Ritz residual or numerical Cholesky, no ground lower if either gate fails, preserve scoped diagnostic.
budget: 2CPU/30min/3GiB maximum; preflight memory with concurrent AP16 cap3.5GiB, no full dense 12870x12870 C/R; block projections and exact streamed/residual. No WSL/GPU or public submission; independent proof mandatory.
---

Actual refresh/audit2abc0316ae22d19edbce2f0bbcb9f3d63c030f852441660e93506400c4825e0f clean; exact q archive9f4e08e3, other owner FCC log only. Fixed target plus fixed recurrence one candidate. User wants FP32 accuracy, not numerical-only.

**Done:** all full matrix-residual and C-positive gates independently exact PASS; E0 [−20.112711534276,−20.112711434276]t width1e-7, unique IEEE binary32. No external acceptance.
