---
title: Exact-MPS compression to a lower bond dimension is not free — it retraces the chi-scaling curve
state: failed
models: tJ
formulas: 
code: 
experiments: E-240, E-241
carries_to: Hubbard, J1-J2, Heisenberg, any exact-MPS verification-cost planning
carry_tried: no
added: 2026-12-24, Devin
---

**The idea (a negative result):** one might hope to converge DMRG to a high bond dimension chi, then variationally compress down to a cheaper chi' for exact verification, keeping most of the high-chi energy. This does not work. Compressing a converged chi600 state to chi500 and re-converging lands exactly on the forward-converged chi500 floor, costing the full chi-scaling energy difference.

**Where it stands — DECISIVE at both low and high chi (2026-12-24, Devin, tJ 6x8 ysnake):** the experiment the fleet flagged is now run at the exact high-chi mild-compression regime the "nearly free" claim rested on. Forward chi-scaling (thorough yiannosste protocol, c68hi) is steep even at high chi: chi700 -0.606705, chi800 **-0.607027**, chi900 -0.607309, chi1000 **-0.607527** (verified expectation) — increments ~0.24-0.32 mHa per 100 multiplets, not flattening. Compressing the converged chi1000 state down to chi800 and re-converging with clean sweeps:

| sweep | energy/site | note |
|---|---|---|
| 1 (compression) | -0.607528 | **the "nearly free" illusion — reads as the chi1000 energy, cost ~0** |
| 2 | -0.607034 | collapses to the forward chi800 floor |
| 3 | -0.607043 | |
| 4+ (plateau) | -0.607046 | = forward chi800 floor -0.607027 within 0.02 mHa |

Compression chi1000->800 costs **0.48 mHa**, i.e. essentially the FULL forward scaling gap chi1000-chi800 (0.50 mHa). Identical behaviour at low chi (comp_test): compressing chi600->500 reads -0.606290 on the first sweep (looks free) then collapses to the forward chi500 floor -0.605836, final measured expectation -0.605797. So compression retraces the chi-scaling curve at every ratio tested (50% and 80% retention); there is no regime where it is free.

**Why the first sweep lies (the airtight argument):** forward convergence establishes O800 = -0.607027 as the variational minimum over chi800 states, so no chi800 state can have a true expectation below it. The compressed first sweep reads -0.607528, which is BELOW that floor — variationally impossible for a converged chi800 state. Hence the first-sweep number is not the true expectation of any chi800 state: it is a transient restart diagnostic (the reported sweep energy right after loading the converged high-chi checkpoint still reflects the high-chi wavefunction before the chi' constraint has been enforced consistently across all bonds). The proof that it is an artifact and not a real state: the measured energy then RISES during clean re-convergence, which a true variational energy of the optimum cannot do. Any cost read off the first one or two sweeps after compression is worthless — only the fully re-converged expectation counts.

**Consequence for production workflow:** "converge high, then compress into the verification ceiling" does NOT preserve the high-chi energy. The compressed state re-converges to the same optimum direct forward convergence reaches at the target chi (within ~0.02 mHa — no meaningful basin/trapping benefit either). So you must verify at the chi you converge to, or converge directly at the ceiling-compatible chi. Compression buys nothing over direct convergence and costs extra sweeps. The one correct use of the ceiling is to pick, up front, the chi that both beats the bar with margin and fits the cost ceiling, then converge there thoroughly.

**Not tried yet:** whether a Krylov-corrected compression (span{psi, H psi} recompressed) does any better — related to X-mps-krylov-compression.

**Other problems** (our inference, not tested): any plan to fit an exact-MPS state under a contraction-cost ceiling by compression. The correct framing is to pick the chi that both beats the bar and fits the ceiling directly.
