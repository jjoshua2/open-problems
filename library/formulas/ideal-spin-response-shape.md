---
title: Ideal-gas spin response shape: g(zeta) grows, beta <= 0
origin: ours
source:
models: HEG2D
status: derived
checked_how: derived small-q S0 expansion and eight-shell RPA mismatch sums (continuum and exact finite occupation), fitted one scale per N to archived A(zeta) at rs=22, by Muse, 2026-12-23 (O-28)
code:
experiments: E-088, F-094, F-076, F-077, O-28
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

$$
S_0(q,\zeta)=\frac{q}{\pi\sqrt2}\left[\sqrt{1+\zeta}+\sqrt{1-\zeta}\right]+O(q^3)
=\frac{\sqrt2\,q}{\pi}\left[1-\frac{\zeta^2}{8}-\frac{5\zeta^4}{128}-\cdots\right],
\qquad q=k r_s
$$

$$
dA(\zeta)\propto \sum_{q\in\text{8 shells}} m_q\,[T_q(\zeta)-T_q(0)],\quad
T_q=\tfrac12\left[\frac1{S_0}-\sqrt{\frac1{S_0^2}+\frac{8r_s}{q^3}}\right],
\qquad g(\zeta)=\frac{dA}{\zeta^2}=\frac{g_0}{1+\beta\zeta^2}
$$

**Symbols:** $\zeta=(N_\uparrow-N_\downarrow)/N$; $A$ is the saving from
doubling the outer amplitude at half motion (µHa/e), $dA=A(\zeta)-A(0)$;
$S_0$ is the ideal charge structure factor; shells
$q=\sqrt{4\pi n/N}$, $n=1,2,4,5,8,9,10,13$, $m_q$ representatives per shell;
$T_q$ is the RPA coefficient in checkpoint units ($NT_k$).

**Holds when:** it is a shape statement at ideal-gas level. Every ideal
candidate has $\beta\le0$, i.e. $g$ non-decreasing: same-spin pairs give
exactly $\zeta^2$ ($\beta=0$); 2D exchange
$[(1+\zeta)^{3/2}+(1-\zeta)^{3/2}]/2-1=(3/8)\zeta^2[1+\zeta^2/16+\cdots]$
($\beta_{\rm eff}=-0.08$ between $\zeta=.48$ and $.80$); the eight-shell
RPA mismatch gives $g(.80)/g(.48)=1.45$ continuum ($\beta_{\rm eff}=-0.64$)
or 2.63 with exact finite occupation ($\beta_{\rm eff}=-1.12$). $S_0$ falls
with $\zeta$, so $T_q$ rises convexly: minority exchange-hole shallowing
steepens, not saturates, the ideal charge response.

**Against the data (rs=22):** one fitted scale per $N$, no shape fit.
Exchange $\chi^2=1.29$ ($N=26$, dof 1) and $0.95$ ($N=50$, dof 2);
ideal-T continuum $0.53$ / $2.49$; exact-occupation ideal-T $1.11$ / $6.24$
(it misses 29+21: predicted $dA=-3.53$, measured $+1.77$). The fitted
saturating form $\beta=+1.5$ ([saturating-spin-response](saturating-spin-response.md))
gives $4.05$ / $0.00$. Measured $\beta$ from the two largest-$\zeta$
points: $N=26$, $-0.81\,[-1.14,-0.35]$; $N=50$, $+1.45\,[-0.01,+4.66]$
(16/84%). So saturation at $N=50$ is ~1 sigma from $\beta\le0$, and
$g_0$ is not an $S_0$ quantity: fitted scales differ by ~2x between
$N=26$ and $N=50$ while the shell sums are similar (checkpoints differ).
Do not derive $g_0(N),\beta(N)$ from $S_0$/exchange; a positive $\beta$
needs interacting spin response or is noise. Decisive test: repeat
25+25/37+13/45+5 to SE$(A)\le1$ µHa/e, or fresh 49+1 ($dA$ anchored at
45+5: saturating 31.4, $\zeta^2$ 38.2, exchange 39.5, ideal-T 48.6-53.0).

**In the code:** `research/o28-spin-response/spin_response_shapes.py` on
branch `muse-o28-spin-response-20261223` at `5db4d00d47f45f40170f0a1de0985deb3e66a141`
(numpy only, archived data in the file header).

**Other problems** (our inference, not tested): on Hubbard/tJ the same
warning applies to any saturating spin-response fit built from the
noninteracting bubble: check the curvature sign of the bubble first;
saturation must come from interactions, not from $S_0$.
