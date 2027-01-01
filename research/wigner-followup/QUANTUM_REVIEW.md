# Independent review of the dilute quantum argument

**Verdict — pass conditional on the specified classical inputs.** I found no gap in
[QUANTUM.md](https://github.com/jjoshua2/open-problems/blob/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian/QUANTUM.md)
at `ba4097d528fdbd5b33915b72d8e44c676bd4b4eb` under the hypotheses below.
The short-period qualification in the text is essential to reading the displayed
theorem. The separate [gradient bound](FORCE.md) is a new argument and has a
different review status.

The quantum and [classical](https://github.com/jjoshua2/open-problems/blob/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian/RIGIDITY.md)
files were matched to Git blobs `5d221777b387ba25f13b28c2808f86f0147c943d` and
`3d213c83ec7d72744a53bd8e9632aab6e00c03b5`. The review treats the classical
statements as inputs. It does not validate the underlying minorants, their
formalization, a sampler, any benchmark entry or a certified register.

| Conclusion checked | Inputs and scope |
|---|---|
| Upper part of (6) | Localized determinants with fixed spin populations, no extra momentum constraint, all compatible indices or sufficiently large squares, $r_s\ge625$ |
| Local probability (7) | Upper trial, scaled energy excess at most $\eta$ above the ground state, classical §§1–4. Use the lift if labels can repeat |
| Original lower part of (6) and separate kinetic and potential orders | Classical (1)–(3), regularity count and (5). Shortest scaled period $>3a$. Separate orders need total scaled excess $O(\ell^{-1/2})$ |
| Homogeneous strain | Density-one Bravais family, regular self included. Independent of the lower-bound proof |

## Normalization and upper trial

For $\ell=\sqrt\pi r_s$, the scaled cell has area $N$. The mean-zero potential
and its regular self value scale as inverse length. Scaling the quadratic form
of $-\Delta/2$ costs $\ell^{-2}$ before multiplying the energy by $\ell$. Thus
the excess **per particle** splits as $\mathbb E D+K/(2\ell)$ with the stated
mean kinetic norm. All ensuing uses of nonnegativity are valid for this kernel.

For the rectangular cell, $2mn=(ma)(\sqrt3na)$ since $a^2=2/\sqrt3$.
Both lengths exceed or equal $\sqrt N$ and differ from it by less than
$\sqrt3a$. This gives $M-N=O(\sqrt N)$, $\|F-I\|=O(N^{-1/2})$ and singular values
at least $.99$ for $N\ge35000$ (one sufficient cutoff).
Before deletion the background in the Gaussian formula must use covolume
$V=N/M$. At small $t$ the zero mode cancels, so differentiating the remaining
dual sum costs at most a polynomial in $1/t$ times $e^{-c/t}$. At large $t$
the derivative of the direct off-origin terms decays exponentially and the
background derivative is $O(1/t)$. Both are integrable against $dt/\sqrt t$,
uniformly near $I$. This gives the required Lipschitz estimate without
assuming the compression is area preserving.

In the fixed square let $G$ be the mean-zero pair kernel and $h_0$ half its
regular value. For any $q$ retained sites the energy per point is
$h_0+q^{-1}\sum_{i<j}G(x_i-x_j)$. Conditioning on a uniform $N$-subset gives
$h_0+(N-1)(w_M-h_0)/(M-1)$ exactly. In particular the self term does not acquire
the pair-inclusion factor, and the change of the neutralizer requires no
extra constant. This proves existence of the subset at every sufficiently
large $N$, including primes.

With $y=|x|^2/h^2$ the orbital probability density in $y$ is $3(1-y)^2$ on
$[0,1]$. Its mean is $1/4$ and the scaled Dirichlet integral is
$12\int_0^1y\,dy/h^2=6/h^2$. The zero trace at the edge gives an $H^1$ orbital.
The support disks are disjoint on the torus, including under periodic extension.
Normalizing each spin determinant, the expansion against symmetric position
observables leaves independent displacements up to permutations. Self images
do not move relative to their parent.

For each nonself pair $\mathbb E|\xi|^2=h^2/2$ and the segment stays at least
$.8$ of the original length. Differentiating the Gaussian formula twice
justifies the image Hessian directly, since the absolute derivative integrals
are $O(|x|^{-3})$ and the subtracted mean has zero derivative. The factors
from the unordered pair sum, Taylor remainder, Hessian norm and displacement
variance give $\tfrac12\cdot\tfrac12\cdot2\cdot h^2/2=h^2/4$.
The shell bound in the paper is conservative. The check below also gives
$\sum_{p\ne0}|p|^{-3}<9$ on the triangular array, and after distortion the
sum is still $<10$. Using the paper's 16, the trial coefficient is
$12/\sqrt\pi+16/[16(.8)^3]<9$ as claimed.

## Original lower field and probability statement

On the support of $\chi$, $|x|^2\le1.1a^2$. With $W=\sum\chi$, weighted
Cauchy–Schwarz gives
$|B_i|^2\le1.1a^2 W(1+W)^{-2}\sum\chi(s)(s-1)^2$.
This is paid by (5). The denominator cannot vanish.
At a regular site $|s-1|\le2\epsilon_0+\epsilon_0^2<3\epsilon_0$, so the cutoff
is on its plateau. The gap to the other radii leaves the denominator seven
locally. Self images do not contribute. The diagonal divergence is at least
$6[4(1-10^{-3})^2-2]/7>1/2$.

The quotient rule costs at most $C J_i$ off the regular set, including when
many terms are in the transition region. One must sum **incidences**, since
a bound on the number of exceptional labels alone cannot price a cluster.
From (2), some $t\in[1,2]$ has $L(t)\le2a\sqrt{2\pi}\,ND$. For the actual
exceptional set $I$, (3) then bounds $\sum_{i\in I}J_i$ by
$e^{2(1.2)^2}[2(1+m(t))|I|+3L(t)]=O(ND)$. The chosen $t$ disappears from the
resulting pointwise bound, so a measurable selection is unnecessary.

The cutoff field itself is smooth and periodic at coincidences. Only finitely
many images enter locally, and a coincident displacement is outside the support.
Diagonals have zero measure in any normalizable position density. For
$H^1$ states use $\nabla|\Psi|^2=2\operatorname{Re}(\bar\Psi\nabla\Psi)$ in
$L^1$. Cauchy–Schwarz across labels, spin and mixture weights gives the factor
$2\sqrt{C_1\mathcal D K}$ with no extra $N$. For
$\mathcal D\le1/(4C_2)$ one gets $\mathcal D K\ge1/(64C_1)$, hence the claimed
$1/\sqrt{32C_1\ell}$. Otherwise a fixed positive bound suffices. If the sum is
$O(\ell^{-1/2})$, the two nonnegative terms have product at least
$1/(128C_1\ell)$ eventually, proving the separate orders.

For (7), conditioning on positions turns a uniformly random tag into the bad
fraction. Taking expectations bounds the fraction by $C_\epsilon\mathbb E D$.
The upper trial and kinetic positivity finish the proof. The conclusion holds
along joint limits $N,r_s\to\infty$ with $\eta\to0$ for each fixed tolerance.
For the square energy upper bound the finite-size error need not be of the
quantum order in an arbitrary joint limit. $N\ge\ell$ suffices, as does
taking the thermodynamic limit first. On compatible cells large index alone
does not imply a growing shortest period. These statements establish neither
a common orientation nor a finite-density phase.

## Strain and fresh checks

For an orbit of a vector of squared scaled length $s$, the deformation changes
$s$ by $2s\lambda\cos(2\theta)+2s\lambda^2+O(s|\lambda|^3)$. Averaging the
Gaussian gives the coefficient $t^2m''+2tm'$. Subtracting the background in
$q=m-\pi a^2/t$ leaves this expression unchanged. The two boundary terms
$t^{3/2}q'$ and $t^{1/2}q$ vanish at both ends by the same direct and reciprocal
estimates, yielding $-w_A/4$. The quoted $0.4901289473$ is the coefficient of
$\lambda^2$, **half** the second derivative. Odd cubic terms need not cancel
without symmetrization.

I wrote [quantum_check.py](quantum_check.py) independently of the package scripts.
Run with assertions enabled using Python 3.12.16 and mpmath 1.3.0.

```sh
python3 -B quantum_check.py
```

[Recorded output](quantum_check.txt) includes exact rational checks of the
orbital and constant margins, and numerical checks of all 792 deletions for
each of $12\to5$ and $12\to7$ in fixed square kernels. Omitting the self correction
fails both fixtures. A high-precision self-dual Ewald split checks the strain
coefficient and its odd contamination. A fourth-order difference tests the
shell field at regular, coincident and crowded sites. The six free-pair
configuration tests concern the new gradient argument only. Finite differences
and truncated sums are diagnostics. The analytic derivations carry the claims.
