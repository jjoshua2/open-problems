---
title: Parameter derivative of the pair-relative kinetic energy on compressed samples
origin: ours
source:
models: HEG2D
status: derived
checked_how: Analytic odd two-body wave in 2D and 3D with sign change, second-order convergence, parameter differences in two real 21-electron fits
code: relative-kinetic-training
carries_to: HEG3D
carry_tried: partly
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

In scaled coordinates $X=R/r_s$, $c=(X_i+X_j)/2$ and $r=X_i-X_j$ give $\Delta_i+\Delta_j=\Delta_c/2+2\Delta_r$. For $O_a=\partial_{\theta_a}\log|\psi|$ and the $2d$ shifts of $r$ by $\pm h$ at fixed $c$, differentiate the discrete kinetic ratio to get
$$J_a=-\frac{10^6}{Nr_s^2h^2}\sum_{\pm,\nu}\frac{\psi(X^\pm)}{\psi(X)}(O_a(X^\pm)-O_a(X)).$$
The signed ratio matters on stencils crossing a node. This expression in µHa per particle is exact for the difference stencil away from evaluation zeros. Test $\psi=r_x e^{t|r|^2}$ against $\Delta_r\psi/\psi=2t(d+2)+4t^2|r|^2$.

For a local-energy residual $b$, a positive training penalty proportional to $\|b+J\delta\|^2$ gives a Gauss-Newton correction. Differentiating only the relative kinetic part is a heuristic. Use the full local energies and fresh chains for measuring gains. The 3D check tests only the two-particle identity.
