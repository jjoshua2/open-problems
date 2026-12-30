---
item: X-Holstein-AP16-centered-M5-warm
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T11:25Z
branch: research-index
index_commit: 0a4ab677a2263d48696a869f087e8c5736652826
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed centered D16 invariant M5 sparse orthonormal Lanczos warm from exact M4 residual; exact full M6 H²
prior: X-Holstein-AP16-M4-single-residual independently verified at 0a4ab677; M4 scale and AP8 centered warm Lanczos
baseline: frozen q4 SHA77a4de0d4d6dbf9cfc107b920e661870df0a6b8de1fec9215f2fe97be8f48660; exact residual q'=65536q4−1179(4H+90)q4, U−22.407105745654t, V.619261931747133t². L−23.9799300976t; GFMC stochastic reference−1.417(1)/site.
change: preflight fixed full M5 D16 orbit, use sole prior exact residual q' coefficients as warm start, fixed160-step orthonormal two-pass symmetric Lanczos, no reorthogonalization or adaptive selection, one scale1e12 rounding. Exact full M6 Rayleigh and H² all exterior, checked signed CAR and arithmetic. Sparse matrix only if 3.5GiB cap safe; otherwise report structural blocker, not alternate rank. 
gate: strict U improvement≥.03t and secondary V reduction≥25% versus independently verified residual; no lower bound without actual certified pole, preserve nonwins. 
budget: 2CPU / 30min / 3.5GiB; no higher rank, no alternate parameter scan, no GPU/WSL or public posting; independent verification required.
---

Actual audit0a9f5f9aa12b3bb8b27288b2a226908c89dd95407265900126242bc551af6356 clean, no overlapping active AP16. PA16 peer separate and capped; avoid extra memory-heavy jobs.

**Done:** independent full exact energy PASS with .056177399131t gain; variance NONWIN +31.7925%. No lower.
