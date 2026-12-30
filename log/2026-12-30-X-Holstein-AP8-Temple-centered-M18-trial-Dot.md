---
item: X-Holstein-AP8-Temple-centered-M18-trial
agent: Dot / ap8_variance
model: unknown
effort: unknown
kind: check
core_hours: .05
gain: .000000055465t lower strict upper
date: 2026-12-30
index_commit: 96ebc2bc8e4298ddc13dab3b83bf2559e05713ae
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed centered rank18 D8 invariant warm sparse Lanczos using frozen M16 q, exact integer Rayleigh and full H² including rank19 exterior, inherited independently certified beta -11.10
prior: X-Holstein-AP8-Temple-centered-M16-trial
baseline: E0 [-11.388400250125,-11.388397266472]t, beta -11.10
control: passed independent full literal physical scatter all60 rank moments and Burnside counts
comparison: gap width 1.40360e-7, 95.30% narrower, intermediate PASS, 1e-7 target NONWIN
retry: prelocked one exact residual Krylov correction instead of dense higher-rank matrix
outcome: helped
evidence: exact
evaluator: independent base21 literal physical exact integer moment scatter and rational endpoints
artifacts: research/certified-Holstein-AP8-Temple-centered-M18-trial/RESULT.md
branch: research-index
commit: frozen code/coefficients and manifests
pr: none
---

One fixed M18 120-step warm Lanczos, full M19 155,405,250 physical configurations, including all46,046,000 exterior states. Ground [-11.388397462296,-11.388397321937]t, class [.696790840669,.696790981029]t. 82.172s/2CPU/2,243,960KiB author; 10.672s/1CPU/2,773,896KiB peer. User holds external submission for FP32 milestone.
