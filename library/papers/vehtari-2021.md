---
title: Rank-normalization, folding, and localization: an improved R-hat for assessing convergence of MCMC
authors: A. Vehtari, A. Gelman, D. Simpson, B. Carpenter, P.-C. Buerkner
year: 2021
link: https://arxiv.org/abs/1903.08008
code: none given
code_licence: 
models: all
systems: none, a statistics paper
energy_kind: none
comparable: no, it defines the convergence tests the verifier uses
read: part
experiments: E-174
entries: 
added: 2026-12-23, Claude
---

**Main result:** the classic R-hat misses chains that share a mean but differ in spread, or that have heavy tails. Replacing draws by normal scores of their ranks (Eq. 14), and doing it again for distances from the median (Eq. 15), fixes both. The larger of the two is reported.

**What we use it for:** the verifier's mixing gate and its effective sample size follow Eqs. 1 to 4 and 10 to 15.

**Watch out for:**

- The paper asks for R-hat below 1.01 and a rank-normalised effective sample size above 400. The verifier fails a run only above 1.05, and wants 10000 samples for a clean pass.
- Its code caps the effective size at S log10(S), and so does the verifier.
- Read through a page reader, equations 1 to 4, 7, 10 and 12 to 15 and section 2 only.
