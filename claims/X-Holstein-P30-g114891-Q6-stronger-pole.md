---
item: X-Holstein-P30-g114891-Q6-stronger-pole
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T23:04Z
branch: research-index
index_commit: f478c52fb91e379906d9c023776da53cca18c7ca
system: Holstein/chain_30_P_f1_w0.5_g1.14891
method: fixed six-residue-class vacuum-excluded norm-lumped operator continued-fraction complement, single stronger second-k0 pole -3.04, frozen rank4 Rayleigh moments
prior: research/certified-Holstein-P30-adjacent-coupling-CF-Temple/INDEPENDENT_AUDIT.md (Q5 M18 CF pole -3.09, stronger -3.0 failed frozen witness), log/2026-12-29-X-Holstein-P30-g114891-rank4-Temple-Dot.md
baseline: exact rank4 U -3.151794180920, variance7.21812971159908996e-7, strict L -3.151805861843 with beta -3.09; old allowance L -3.1518020995; source7816e231157ea649fe18a39f3fac58b1f0410129
change: use divisor6 instead of5 (30 divisible by both), complete M18 vacuum-excluded six-mode quotient, same full CF infinite central-tail inverse and all literal other occupations, single fixed beta -3.04. Reproduce historical pole and matched Q5 frozen witness at -3.04 (no new Q5 fit); one fixed numerical positive-vector proposal for Q6 only, exact rational/directed all retained rows. If full pole passes, use already frozen rank4 exact moments to obtain strict lower, no new rank or trial state.
gate: exact nonlinear norm-lump with vacuum exclusion and complete quotient cyclic action, valid full complement inverse, positive pivots and complete directed Q6 PSD; numerical screen is not proof. Required new active strict L >= old allowance +1 micro-t and strict interval <=10 micro-t. If target fails, retain exact scoped witness or honest unresolved; no physics impossibility from proposal. Upper unchanged, no claim for all-momentum excitation.
budget: 2 cores/12min/2GiB soft cap, fixed Q6 M18 and fixed beta -3.04, fixed central tail cutoff64 as prior guarded, one fixed positive-vector proposal, no beta/divisor/M/rank scan. Preflight exact row and bank sizes; stop if unsupported or unsafe.
---

**Overlap check.** Latest actual audit6f284e1→f478c52 one edited claim and one new log OK, zero issues. All prior P30 rank2/3/4 claims closed; no rank5. This changes the spectral-pole certificate, not wavefunction/rank, distinct from prior Q5 and prior numerical target failure. Goal addresses strict lower bottleneck using existing fixed Rayleigh moments. No blind/MC or public-post changes. Independent alternate replay mandatory.

**Progress.** Independent FULL PASS of scoped strict nonwin. Exact normalized directed Q6 comparator ray [−.002959764499,−.002959764498]t at fixed −3.04, full census and old Q5−3.09 control match. No new physical pole/lower, no inference about actual auxiliary spectrum. Author2fad01b7f66f439ae72257dc97f31a38b9031508 and peer c8bdd9d66aada0901719914a1d045e07c107065f. No target/divisor/rank scan.
