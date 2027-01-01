---
title: A susceptibility ratio and a test for dark levels
origin: standard
source: 
models: J1J2
status: derived
checked_how: Codex, 2027-01-01 UTC. Archived control intervals and zero-magnetization calculations on 16,18,20,26 sites
code:
experiments:
carries_to:
carry_tried: no
added: 2027-01-01, Codex
---

For a probe O per spin coupled as $-NhO$ and a nondegenerate ground vector v, let $y=(O-\langle O\rangle)v$. Then $\chi_O=2N\langle y,(H-E_0)^{-1}_{v^\perp} y\rangle$. Comparing $\chi_D/\chi_M$ at two couplings cancels constant choices of probe scale. M is staggered z magnetization and D is the horizontal minus vertical exchange divided by twice the site count.

The [sector solve](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/spin/reduced.py) checks whether the lowest excitation has the required translation and spin inversion labels. The 26-site test rejects a universal tenfold change. Small gaps amplify allowed matrix elements only.

[Derivation and replay](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/spin/README.md) · [X-j1j2-probe-size](../../log/2027-01-01-X-j1j2-probe-size-Codex.md)
