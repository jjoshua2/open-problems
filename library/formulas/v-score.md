---
title: V-score: variance over squared energy distance
origin: paper
source: wu-2024
models: Hubbard, J1J2, Heisenberg, TFIsing
status: checked
checked_how: Claude 2026-12-23: read in the verifier, reference energy checked as the average of H over a 2x3 Hubbard sector (5.3333, exact), score of PR 138's log recomputed (0.0822). The equation in Wu 2024 was not reread: our text extract has lost it
code: verifier-gates-and-decision
experiments: 
added: 2026-12-23, Claude
---

$$
V=\frac{N_{dof} \mathrm{Var}(H)}{(E-E_\infty)^2}
$$

**Symbols:** $\mathrm{Var}(H)=\langle H^2\rangle-\langle H\rangle^2$ and $E$ are totals. $N_{dof}$ is the number of sites for spins and the number of electrons for Hubbard and t-J. $E_\infty$ is the average energy of the whole sector: 0 for the Pauli spin models, $UN_\uparrow N_\downarrow/N$ for Hubbard.

**Holds when:** the reference is defined. The verifier leaves the score empty for the electron gas, t-J, hydrogen and impurity models. A number quoted for those uses someone's own reference.

**Watch out for:** with a per-site variance, $N$ has to be put back: $\mathrm{Var}(H)=N^2 \mathrm{Var}(H/N)$. 0 means an exact eigenstate, not necessarily the ground state.

**In the code:** [score](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/measure.py#L117-L123), [references](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/instance.py#L188-L231).
