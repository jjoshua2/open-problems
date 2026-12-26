---
title: Self-similar residual spectrum hypothesis for MPS truncation error
origin: ours
source:
models: tJ, Hubbard, J1J2, Heisenberg
status: checked
checked_how: exponent-ratio test on exact-referenced tJ 4x4 converged ladder 2026-12-26 — alpha/beta converges to 0.841 vs predicted 0.833, chi168-261 pair ratios 5.06:6.03:1 vs predicted 5:6:1; confirmation on further ladders pending
code:
experiments: E-242, E-243
carries_to: all lattice MPS extrapolation
carry_tried: no
added: 2026-12-26, X-variance-power-extrapolation (Devin)
---

Model the residual contamination of a chi-limited MPS ground state as a self-similar
excitation spectrum: the weight density over excitation energy is

$$
w(\varepsilon, \chi) = A(\chi)\, f\!\left(\varepsilon / \varepsilon^*(\chi)\right)
$$

with total residual weight $x \sim \chi^{-w}$ and characteristic residual scale
$\varepsilon^* \sim \chi^{s}$. Then

$$
g = \int \varepsilon w\, d\varepsilon \sim \chi^{-(w-s)}, \qquad
v = \int \varepsilon^2 w\, d\varepsilon \sim \chi^{-(w-2s)}, \qquad
\omega = v/g \sim \chi^{s}
$$

so the energy gap obeys a pure power law in the variance,

$$
g = c\, v^{p}, \qquad p = \frac{w - s}{w - 2s},
$$

and the three measurable chi-exponents — beta of the gap, alpha of the variance, gamma of
omega — are locked together:

$$
\alpha/\beta = 1/p, \qquad \beta - \alpha = \gamma \;\; \text{(exactly, since } v = \omega g \text{)}, \qquad
\frac{s}{w} = \frac{p-1}{2p-1}.
$$

For the measured universal $p \in [1.15, 1.25]$ the scale-growth ratio $s/w \in [0.115, 0.167]$;
p = 1.2 exactly gives the integer ratio alpha : beta : gamma = 5 : 6 : 1.

**Symbols:** chi = bond dimension (multiplets); g = energy above exact; v = variance of the
state; eps* = characteristic excitation energy of the residual contamination; w, s =
power-law exponents of the residual weight decay and scale growth.

**Holds when:** the asymptotic regime of the variance power law (relative gap below ~5e-3,
alpha rising or stable — the E-243 diagnostic). The derivation additionally assumes
self-similarity of the residual spectrum, which is NOT yet measured — the ratio test
alpha/beta = 1/p on independently measured exponents is the falsifiable content. Failure
means the residual spectrum changes shape as it shrinks, not just scale.

**Why it matters:** this is the first closed theoretical structure explaining WHY the
universal exponent should exist at all. It converts the extrapolation protocol from pure
phenomenology into a testable physical picture: measure alpha, beta, gamma independently on
one converged ladder; if alpha/beta = 1/p fails the extrapolation should not be trusted even
in the asymptotic regime. The omega-growth mechanism (residual lives at high excitation
energies, E-242) is the microscopic picture behind eps* growing with chi.

**Other problems** (our inference, not tested): if confirmed, the ratio test is a cheap
sufficient-statistic for extrapolation validity on every lattice row — three exponents from
one ladder, no reference energy needed.
