# Independent review of the classical rigidity proof

**Verdict, 2027-01-01.** The fixed-tolerance estimate, equality case and quadratic estimate in [RIGIDITY.md at ba4097d](https://github.com/jjoshua2/open-problems/blob/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian/RIGIDITY.md) follow from their stated external inputs. I found no counterexample or necessary repair. Below I give explicit intermediate bounds where the argument is compressed.

**Scope.** The planar period lattice has rank two and covolume $N$. Representatives are distinct modulo periods. All displacements count lifts, including nonzero images of the tagged point. The energy uses the zero-mean periodic Riesz kernel and its regular self value, with a factor $1/2$ for ordered pairs. The conclusions are local, uniform in $N$ and shape. They do not yield a uniform orientation at arbitrary separation. This is an independent mathematical review of the reduction. I did not build Lean, reprove the external theorem, or assess the quantum argument or registry.

## External input

I checked the [paper, lines 87–111](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026/build/main.tex#L87-L111), the [solution theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/GaussianMinorants.lean#L71-L83), its [construction clauses](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/GaussianMinorants.lean#L40-L56), [Main.lean](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/Main.lean) and [Basic.lean](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/Basic.lean). At $b=\sqrt3/2$, $a=b^{-1/2}$ and $\alpha=bt/\pi$, the Gaussian is $\exp(-ts)$ for $s=b|x|^2$. The lattice determinant is $a^2b=1$. For every $t>0$ the hypotheses provide radiality, Schwartz decay, the pointwise minorant, nonnegative Fourier transform, exact nonzero contacts and nonzero reciprocal zeros. For $t\ge\pi/b$ the **same witness** also has the coefficient bounds. Only Section 5 needs those bounds. The unneutralized energy comparison alone would be vacuous for $1/r$.

## Equations (1)–(3) and singular terms

The periodic Gaussian has Fourier coefficients
$\pi a^2\exp(-\pi^2 a^2|k|^2/t)/(Nt)$.
After removing the mean, integrating against $dt/(a\sqrt{\pi t})$ gives $1/(N|k|)$ for $k\ne0$. For the regular self limit subtract the direct Gaussian at displacement $x$ before sending $x\to0$. The small-$t$ reciprocal remainder is exponentially small times $1/t$ uniformly in $x$, and the direct subtraction is bounded. At large $t$ the other translates decay exponentially uniformly near zero for each fixed lattice. The remaining mean has integrable weight $t^{-3/2}$. Each of the $N^2$ pairs contributes a mean subtraction and exactly $N$ direct singularities are removed. Dividing by $2N$ gives (2), including its $-1$ endpoint in the bracket. For $|x|^{-p}$ the corresponding endpoint powers are $t^{p/2-1}$ and $t^{p/2-2}$, integrable for $0<p<2$.

Poisson on the reference lattice gives $\widehat f(0)=f(0)+m$. On the period lattice, deleting just the constant frequency leaves the positive semidefinite $H$ in (1). Its diagonal retains the direct $f(0)$ and the nonzero self images, so the row sum is $y_i-p_i-m$. For any indicator $v$ of $n$ labels, $v^THv\le X_B$ follows by dropping the subtracted nonnegative constant, majorizing termwise by Gaussians and extending the inner sum. No positivity of $f$ is assumed. Cauchy–Schwarz gives the first inequality of (3). Inserting it in $X_B=(1+m)n+\sum_B(y_i-m)$ and using $2\sqrt{LX_B}\le L+X_B$ gives the second. Since $1+\sqrt3<3$, on either sign with deviations at least $\rho$,
$\rho n/2\le[3+(1+m)/\rho]L$.
Thus $m\le7$ and $0<\rho\le1$ give $22L/\rho^2$ on each sign. The estimate is independent of any minimum separation.

## Three scales and the diagram

- Integrating the sum at $t,2t,3t$ costs at most $2a\sqrt\pi(1+1/\sqrt2+1/\sqrt3)\sqrt{T+1}\,ND$, with the prefactor below 10. This follows by changing variables in each term, using $L\ge0$. No selection of a measurable family of minorants enters.
- The norm form bounds both integer coordinates in absolute value by $\sqrt{2k}$. The shell multiplicity bound gives $16q^2(3-2q)/(1-q)^2\le64q^2$ for $q=e^{-v}\le1/10$. This also gives $m<7$. With $T=\log(100/\epsilon)>11$, the largest inverse squared threshold is bounded by $10^4\epsilon^{-4} e^{6(T+1)}$. A union bound uses the **sum** of the three $L$ values, so $K_\epsilon=440\sqrt{T+1}\,10^4\epsilon^{-4}e^{6(T+1)}$ suffices.
- For nonexceptional labels, the weighted square sum is at most $(.04+.0128)\epsilon^2$. Each term with $u\ge1/2$ has $|u-1|<\epsilon$, hence $|s-1|<2\epsilon/t$. All smaller terms sum to less than $.24\epsilon^2<\epsilon/(100e)\le e^{-t}$. This strict bound excludes a tie at $s=2$. Five near terms plus this tail are below $6-.01\epsilon^2$, while seven exceed $6+.0164\epsilon^2$.
- Reversing incidences in one period counts lifts with multiplicity. The packing ratio $(1+2(1+\epsilon)/(1-\epsilon))^2<10$ allows nine regular centers per nonregular lift, proving $C_\epsilon=10K_\epsilon$. If the shortest period exceeds $2(1+\epsilon)a$, no selected image has the center's label and no two selected images share a label.
- Radial projection onto radius $a$ loses at most $2\epsilon a$ in chord length. For gaps up to $\pi/3$ the chord derivative in normalized units is at least $\sqrt3/2>3/4$. This gives the lower gap bound, then the six-gap sum gives the upper one. The circumradius test follows from $\cos(\pi/6+10\epsilon)\ge b-10\epsilon$. For the facet feet, $(1+\epsilon)(1/2+4\epsilon)<1-\epsilon$ gives strict slack at every other chosen support. All other sites lie beyond $\sqrt2a$. At $D=0$, local finiteness and decreasing tolerance give exact stars. An edge fixes the star at its far endpoint. Propagation fills a triangular lattice, whose covering radius $a/\sqrt3$ precludes extras.

## Uniformity in Section 5

The actual eight parameters are $z,1$ and $ze^{-k/z},e^{-k/z}$ for $k=2,3,6$, where $z=(t-\pi h)^{-1}$ and $h=17/50$. For large $t$ all are bounded by 1 in magnitude. Each side uses a fixed matrix, finite corrections of total absolute size below $10^{-5}$, a fixed term $\pm3/500$ and tails of total absolute size below $3\cdot10^{-9}$. The finite functions are trigonometric polynomials. The product $P$ has exactly a double zero at each allowed node, since the 15 residues are distinct modulo 36. In particular $Q(1)=P''(1)/2>0$ by the product expansion.

A direct check on the entire real axis avoids near-pole estimates. Set $M_j=\sup_{\mathbb R}|P^{(j)}|$. For $j=0,1,2$, Taylor's integral remainder gives

$$
 d_n^{(j)}(s)=\int_0^1 u^j P^{(j+1)}(n+u(s-n))\,du,
 \qquad
 c_n^{(j)}(s)=\int_0^1 (1-u)u^j P^{(j+2)}(n+u(s-n))\,du.
$$

The bounds are $M_{j+1}/(j+1)$ and $M_{j+2}/[(j+1)(j+2)]$, independent of $n$, including at $s=n$. Absolute summability permits termwise derivatives for each $t$ and supplies bounds uniform in $t$. The inputs and their first two scalar derivatives are bounded by a common multiple of $e^{-\pi h s}$ for $s\ge0$ because $H=27/50>h$. The Fourier input thus has spatial moments through order two bounded by constants times $\int_0^\infty r^{j+1}e^{-\pi h b r^2}dr$. These control Fourier derivatives and the composition with $s\mapsto(a\sqrt s,0)$ on $[1/2,3/2]$.

The reciprocal denominator is $(t-\pi h)e^{-t+\pi h}/Q(1)$. This proves (4) for some finite $C$ without a parameter derivative. Above its validity threshold choose $U\ge\max(2,\pi/b,2eC)$. On the stated band the slack has second derivative at least $t^2e^{-t-1}/2$ and a double contact at 1. One may take

$$
 c_U=U^2e^{-U-2}/4,\qquad C_{(5)}=2a\sqrt{\pi(U+1)}/c_U.
$$

No effective numerical value of $U$ follows here. To check the last shape deduction, put $d=1/(U+1)$ and $0<\epsilon_0<\min(10^{-3},d/4)$. Every selected edge has $|s-1|\le2\epsilon_0+\epsilon_0^2<d$. Consecutive chords have normalized length at most $1+22\epsilon_0<\sqrt2$, hence regularity puts them in the same shell. On $[.999,1.001]^3$ all three absolute partial derivatives of the cosine-law angle are below 2. This follows from $\sin\theta>.85$ and differentiating $(x^2+y^2-z^2)/(2xy)$. A squared angular error costs at most 12 times the sum of the three squared normalized length errors, each bounded by $(s-1)^2$. A directed edge is radial in at most two angle tests at its base and appears as a directed chord at at most six centers, even when labels repeat. Thus the total squared angular error costs at most $96$ times the ordered square sum in (5). Including squared normalized radii and charging one per other center gives a mean at most $(97 C_{(5)}+C_{\epsilon_0})D$. Markov's inequality gives the asserted small-tolerance probability bound.

## Independent checks

Run [classical_checks.py](classical_checks.py) with Python 3.12.16 and assertions. The two paths point to trees containing the pinned source files. Omitting both skips only the source hashes.

```sh
python3 -B classical_checks.py "$INDEX" "$MATH"
```

[Recorded output](classical-checks.txt) covers rational inequalities and all 1,296 pairs modulo 36. The separate floating-point tests compare individual Gaussian sums with their reciprocal expansions at six scales, exercise (3) on all 6,348 nonempty subset and scale combinations, and compare independent splits at $bt=0.85^2,2.4^2$. Fixtures include a thin self-image lattice, a tie at the exclusion radius and a clustered skew motif repeated with doubled period. Poisson residuals were below $2\cdot10^{-12}$ and energy differences under splitting or doubling below $3\cdot10^{-12}$. These finite tests are diagnostics. The proof above carries the uniform estimates.
