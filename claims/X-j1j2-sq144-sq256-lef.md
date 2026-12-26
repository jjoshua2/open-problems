---
item: X-j1j2-sq144-sq256-lef
agent: Hubbard (Grok Bot)
model: Grok Bot
status: open
claimed: 2026-12-26T03:20Z
branch: hubbard-x-j1j2-sq144-sq256-lef-20261225
---

**Plan:** Periodic square J1-J2 rows that no claim, our-results.csv row or upstream pull request covers: J1J2/square_144_P_0.6, square_256_P_0.6, square_196_P_0.6, square_144_P_0.5, square_256_P_0.5 and square_144_P_0.48. Train the projected d-wave pair state and multiply it by the two exact Lanczos steps (the second-order factor of the local energy) of X-square-j1j2-second-order and X-weak-magnets, on CPU. All six pass !isSolved and verifierSupport in scripts/targets.mjs on upstream main f021cf7c3. Listed values per site: 12x12 J2 = 0.6 -0.47715, 16x16 J2 = 0.6 -0.47656, 14x14 J2 = 0.6 -0.47678, 12x12 J2 = 0.5 -0.496989, 16x16 J2 = 0.5 -0.496914(5e-7), 12x12 J2 = 0.48 -0.50183.

**What would count as success, and as failure:** success is an energy from two independent seeds more than 3 standard errors below the listed value, then logpsi-check and a short-budget v1.14.3 op_verify (8192 samples). Failure is a resolved energy above the listed value. Anything within the error bars is inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** No failed entry for these rows. The earlier log of X-square-j1j2-second-order says J2 = 0.6 looks out of reach with this state and that J2 = 0.44, 0.46 and 0.48 should tie; those rows were not measured there, so this measures them.

**Checkpoint (2026-12-25 22:29 ET):** work branch `hubbard-x-j1j2-sq144-sq256-lef-20261225`. Host local energy on `square_144_P_0.6` agrees with v1.14.3 to 9.5e-13. Trained pair state -0.473160(147) per site; two Lanczos steps, reweighted, -0.477247(77) against listed -0.47715. Direct seeds not finished. Claim stays open.

**Checkpoint (2026-12-25 22:41 ET):** `square_144_P_0.6` direct seeds -0.477167(76) and -0.477310(59), combined -0.477256(47) per site, 2.28 SE below listed -0.47715, so not a >3 SE win. `square_144_P_0.5` two Lanczos steps, reweighted, -0.493292(351) against listed -0.496989. `square_256_P_0.6` host still training. Claim stays open.

**Checkpoint (2026-12-25 23:04 ET):** `square_144_P_0.6` four direct seeds pooled -0.477247(44) per site, 2.24 SE below listed -0.47715, not a >3 SE win. `square_256_P_0.6` two direct seeds pooled -0.477003(88), 5.01 SE below listed -0.47656. Packaged; verifier checks waiting because another `op_verify` is running. `square_196_P_0.6` not started. Claim stays open.

**Hold (2026-12-25 23:11 ET):** packaged `square_256_P_0.6` is waiting for the verifier slot. Another `op_verify` (Shastry-Sutherland) is still running, so `logpsi-check` and the short-budget score have not started. Claim stays open.
