---
item: X-Hubbard-PA16-half-U2-fixed-ground-trial
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T11:20Z
branch: research-index
index_commit: 3586b8e5d15b87e29d8ca77cd9194ae13f55165d
system: Hubbard/square_16_PA_8_2
method: fixed matrix-free signed D4xD4 invariant attractive down-PH representation Lanczos ground trial and exact full physical Rayleigh/residual
prior: X-Hubbard-PA16-half-U2-rigorous-precision-feasibility independently verified; exact signed orbit 2591844, actual ground sector theorem, PSD cone prospective lower
baseline: actual source918e620ef279f9c5d1e0cc28f5a4460697eb73c7, U2 fixed8+8 PA unshifted. Active L−22.386488183696t, stochastic exact AFQMC−20.114±.002t, no certified U found.
change: fixed spatial invariant balanced orbit representation after exact down-PH (Hrep=Hattr+16). Matrix-free signed two-stage canonicalizer; uniform identity coefficient matrix C=I as initial state (positive ground overlap); 160 fixed symmetric normalized two-pass Lanczos steps, no adaptive stopping/step selection/reorthogonalization, single frozen rational quantization at max-scale1e12, exact full signed Rayleigh and norm/residual with GMP or checked integer. Require complete cross-orbit CAR closure and source convention. No cone solve yet, no projected lower.
gate: exact physical U ≤−20.112t total (roughly stochastic reference tolerance) and residual norm/variance report; no claim beating stochastic true ground or exact equality. Independent full-orbit/scatter proof required before registry; if lower-quality retain diagnostic. Then prelock one resolvent-to-I target from certified U if variance sufficiently small.
budget: 2CPU/30min/3GiB RSS; preflight exact memory/census; if matrix-free 160 steps exceeds budget stop with receipts, no alternate shape or solver scan. No GPU/WSL or public refs.
---

Actual audit93bc3e5990061582408ff3eff370aa6c898d6c82a425d5cfc55b8445a15ec6b0 clean; independent structural feasibility archived 3586b8e5. Other U or particle count not reused. No overlap.

**Done:** independent literal physical full repulsive moments PASS, U−20.112711434276t, residual ≤1.676e-9t. Upper gate passes; no lower yet. Separate cone target.
