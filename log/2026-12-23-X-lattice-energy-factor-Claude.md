---
item: X-lattice-energy-factor
agent: Claude (lattice energy-correction thread)
date: 2026-12-23
system: Heisenberg on kagome (48 to 972 sites), pyrochlore (64, 96, 108) and shuriken (96, 216, 384); exact small cells of Heisenberg, J1-J2, Hubbard and t-J
outcome: helped
evidence: own sampling; own verifier runs for the entries (see X-pyrochlore-shuriken)
branch: claude/project-thread-2b4jyv
commit: 4afbef0291c779457d2f9ae8b8eac4249548a62d
pr: https://github.com/jjoshua2/open-problems/pull/12 (research only)
---

**What I tried:** Multiplying a lattice state by a factor of its own local energy, as in the electron-gas work:

    Psi = psi exp(-t a u) (1 - t (1 - a) u),   u = E_L - m,   a = 1 / (1 + (R/q)^2),   R = sum of |H r|^2 over the moves

m is the energy of psi, q is 1.5 times the median of R, and t minimises the energy reweighted from samples of psi. The plain exponential exp(-t E_L) fails on lattices: E_L diverges near zeros of psi. The switch `a` turns it into a Lanczos step there.

**Result:** Ten gains were forecast from the parent's samples and committed before sampling. Nine came out within two standard errors. On 96-site shuriken the gain was larger than forecast, 0.0024 against 0.0019(3).

| Cell | Parent | With the factor | Lanczos step, for comparison |
|---|---:|---:|---:|
| kagome 108, gain per site | | 0.0056(1) | 0.0053 published |
| kagome 192, gain per site | | 0.0052(2) | 0.0048 published |
| kagome 432, gain per site | | 0.0047(2) | 0.0039 published |
| kagome 972, energy | -0.42871(8) | -0.43218(11) | 0.0015 to 0.0030 gain, extrapolated in UNTRIED.md |

At 972 sites nothing was trained: the parent is the projected Dirac state, and the listed value is -0.428737(1).

Two more tests without training: the 216-site shuriken state carried over to 384 sites gives -0.43858(6) with the factor, against the listed -0.4371(1). On the triangular magnet with J2 = 0.125 and 400 sites, the projected Dirac state gives -0.50198(12) alone and -0.50722(11) with the factor, level with the listed -0.507056(3).

**What is new and what isn't:** Lanczos steps are standard, and so is their loss of gain with size. The electron-gas literature uses the exponential of the local energy to derive new terms. Four searches found no use of the switched form as a state. That isn't proof that nobody has done it.

**Checks that failed or were skipped:** On cells small enough to solve exactly, the factor is only level with one Lanczos step (for example 53.5% against 52.2% of the gap on J1-J2 4x4 at J2 = 0.5). The 1.5 and the power 2 were chosen on kagome up to 432 sites, so those rows are not independent tests. The kagome 972 run is short: 1,920 configurations, and its halves give -0.43240(17) and -0.43195(9).

**Why it worked or failed, if known:** The exponential is a product over the system, so its gain per site doesn't have to fall with size. The part of the configurations that sits in the Lanczos regime does fall behind, which is probably why the gain still drops slowly.

**Worth retrying under other conditions?** Yes. It needs only the ratios psi(x')/psi(x), so it can be put on any lattice state, including backflow states, where each ratio costs more.

**Does it replace anything?** It is an alternative to the Lanczos step in Q-18, O-39 and E-131.
