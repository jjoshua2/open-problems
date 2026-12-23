---
title: t-J Hamiltonian with the density term, and what a mismatch would cost
origin: standard
source: sorella-2002
models: tJ
status: checked
checked_how: Claude 2026-12-23: verifier terms, MPO and our kernel compared on 2 sites, 2x3 and 8x8 configurations (1e-13), and Eq. 1 and page 3 of Sorella 2002 read
code: verifier-lattice-scorer, tj-agp-vmc, tj-krylov-basis-state
experiments: V-103, E-134
added: 2026-12-23, Claude
---

$$
H=-t\sum_{\langle ij\rangle\sigma}P (c^\dagger_{i\sigma}c_{j\sigma}+h.c.) P+J\sum_{\langle ij\rangle}\left(\mathbf S_i\cdot\mathbf S_j-\tfrac14 n_i n_j\right)
$$

**Symbols:** $t=1$, $\mathbf S=\boldsymbol\sigma/2$, $P$ removes doubly occupied sites. Energies in units of $t$, per site means $E/N$ with $N$ the number of sites, holes included. One bond with one up and one down electron has exchange energy $-J$ in the singlet (it would be $-3J/4$ without the density term). In the $S^z$ basis: diagonal $-J/2$ per antiparallel bond and 0 per parallel bond, off-diagonal $\pm J/2$ with the fermion sign.

**Checked against Sorella et al. 2002:** their Eq. 1 has the same $-\tfrac14 n_in_j$, the 8x8 cluster is periodic with 8 holes at $J/t=0.4$, and the energies are per site in units of $t$. **Our comparison is like for like.**

| their method | energy per site | kind |
|---|---|---|
| projected BCS with Jastrow | -0.64266(8) | variational |
| fixed node on two Lanczos steps | -0.66672(6) | projected, not a bound we may claim to beat |
| zero-variance extrapolation | -0.671(1) | extrapolated |

**If a paper leaves out the density term:** its energy is higher by $\tfrac J4\sum\langle n_in_j\rangle/N$. At 8 holes on 64 sites and $J=0.4$ that is about 0.15 per site, 50 times the margins we argue about. Check this first for any t-J number.

**In the code:** [verifier](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/tj.py#L253-L277) (it refuses an instance without `nn_term: true`), [our kernel](https://github.com/jjoshua2/open-problems/blob/509e2ba6f8de729100dad58f12b4cf7055c1ef42/qmbl-other-families/vmc_tj_stripe.py#L153-L200).
