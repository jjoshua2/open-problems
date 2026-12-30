---
item: X-Hubbard-PA16-half-U8-cone-FP32
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T12:04Z
branch: research-index
index_commit: 8f58a5424fa5e2191795e10609b18546b43e7e05
system: Hubbard/square_16_PA_8_8
method: fixed attractive spin-reflection cone resolvent to identity, full exact matrix residual and all-block positive certificate at U8
prior: U2/U4/U6 independent exact FP32 cones, U8 ground trial independent exact U evidence but locked energy NONWIN
baseline: actual signed PA16 fixed8+8 U8 sourceaa8df537a3dfb01dc9c90adf939a522f44329009. U−8.638711054401, misses locked U≤−8.64 by .001288945599t; exact variance≤7.69579880e−16 residual≤2.7742e−8; q SHA8e13361760a090517e79accff5fed65bc89376ad9d7e0e7c6dbe43cc351034ed. L−9.62592t. Down-PH Hrep=Hattr+64.
change: sole fixed ell=−72.638711154401t (rep lower U−1e-7), reuse sole U8 frozen 160 recurrence ab SHA98a13092602e0e09a137ce77511af87c6734b460a236de57dc9ed7bf2e4045a8. Same fixed80-digit solve (T160−ell)c=√12870 e1, round float64 coefficients, same 159 replay. One unnormalized signed dyadic C2^-24 quantization ties away, prelock overflow guards. Full exact Frobenius residual ||(A−ell)C−I||²<1, complete signed orbit, exact rational ell; all25 C real irrep blocks fixed positive margin/factor rounding same U2/U4/U6. Stop first failed gate, no target/candidate/solver scan.
gate: full nonzero C PSD and R=(A−ell)C≻0, rigorous L=ell+64=−8.638711154401t by strict positive ground overlap and exact self-adjointness, width1e-7t if independently verified. Separate FP32 precision goal (does NOT rescue U8 fixed upper energy gate NONWIN), no lower from Ritz residual alone; preserve failed exact gate.
budget: 2CPU/30min/3GiB, preflight combined memory, no full dense C/R or WSL/GPU, no public posting, independent proof.
---

Actual prior index audit321a0322a675419a6f8625e6bcc88dace3b9afe09f7440f1af88af64dcbb8861 clean. U8 ground independent exact evidence manifestdeb2139fbd09b3a26a914c995afb47d2a5eea0d8612d106c9b2b82995b83e79d; original nonwin preserved and archived with this claim. New objective independently certify ground interval FP32, no threshold rescue.

**Done:** independent exact full residual and all25 positive blocks PASS, E0 [−8.638711154401,−8.638711054401]t width1e−7, unique FP32. Original upper gate NONWIN preserved; now proved impossible by exact L.
