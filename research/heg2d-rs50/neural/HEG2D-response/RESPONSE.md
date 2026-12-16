# When should the map carry an extra amplitude?

In [the previous experiment](../HEG2D-repair) a density-only rule worked on plain SJB trials and failed on the neural trial at 50. Here we intervene on how much starting correlation is already present, keeping the same 26-electron fractional nodes. The new rule uses a small pilot sample from the target state. No per-target neural training is involved.

## Positive spectral family

Use the [existing field and estimator](../HEG2D-hierarchy/RESPONSE.md) with $L=r_s\sqrt{\pi N}$, $\tau=18.9698943(r_s/50)^{3/2}$, $\kappa=L^2/(2\tau)$, $P=-\tau V_\ell$, and the symmetric displacement derivative $H=\nabla D$. The central interaction uses $\mathrm{erf}(r/(4\sqrt{\tau}))/r$. Put $Q=-\kappa D^TD$ and $R_j=-\kappa D^TH^j(I+16H^2)^{-1}D$.

$$
A=pP+qQ+rR_0+sR_1=pP-\kappa D^Tf(H)D,
\qquad f(h)=\frac{(1,4h)B(1,4h)^T}{1+16h^2},
\qquad B=\begin{pmatrix}q+r&s/8\\s/8&q\end{pmatrix}.
$$

Impose $0\le p\le5$ and $0\preceq B\preceq5I$. The Rayleigh quotient gives $0\le f(h)\le5$ for all real $h$. The motion contribution lies between $5Q$ and zero. This controls the sign of a specific term and leaves the full normalization and mixing questions open.

## One constrained solve

Set $a=(p,q,r,s)^T$. At fixed duration the saved log importance ratio and integration-by-parts energy integrand have forms $\ell+2F^Ta$ and $e=e_0+M^Ta+a^TKa$. The feature vector $F$ includes the duration. At $a_0=(1,1,0,0)^T$, angle brackets denote normalized pilot averages with those weights. Differentiating the empirical ratio gives

$$
g=\langle M+2Ka_0\rangle+2\langle(e-\langle e\rangle)(F-\langle F\rangle)\rangle.
$$

[response.py](response.py) minimizes $g^T(a-a_0)+(a-a_0)^TG(a-a_0)$ over the constraints, with $G=\langle K\rangle+0.01\,\mathrm{diag}(\mathrm{diag}(\langle K\rangle))$. This kinetic approximation omits derivatives of the weights in the curvature. We then shrink the step toward $a_0$ if necessary so the weighted standard deviation of $F^T(a-a_0)$ is at most 0.5. The limits and regularization are design choices informed by earlier archives.

## Exact decision for this quadratic approximation

Define $z=g-2Ga_0$ and

$$
C=\begin{pmatrix}z_r&4z_s\\4z_s&z_q-z_r\end{pmatrix}.
$$

The origin minimizes the constrained quadratic before step limiting **if and only if** $z_p\ge0$ and $C\succeq0$. To see this, expand the difference from zero as $z_p p+\mathrm{tr}(CB)+a^TGa$. All terms are nonnegative under the test. If either sign fails, a sufficiently small positive $p$ or a rank-one $B$ along a negative eigenvector decreases the objective linearly while the quadratic cost grows only to second order. The upper bounds permit those small moves.

Zero means retaining the whole coordinate map with no extra $A$. The [numerical test](diagnostics.json) agreed with the final solver on every row. The pilot and evaluation halves gave the same binary answer on 15/15 neural rows, which share only three underlying ensembles. At 30 and 40, strengths 0, 0.25 and 0.5 selected zero. At 50, only 0 and 0.25 selected zero. A 1,000-resample whole-chain bootstrap gave the zero decision only 58.9% of the time at 50 and 0.25, and 84.4% at 40 and 0.5. There is no sharp physical threshold established here.

For all seven remaining neural rows $B$ had numerical rank one, yielding a single squared linear numerator. The optimizer allowed rank two, which it found on both plain trials at 5. This pattern might arise from the constraint geometry. It does not prove the best physical wavefunction needs just one square.

## Evaluation at eight steps

Positive numbers save µHa per electron. The [reciprocal rule](../HEG2D-repair/law.py) uses $p=1+r_s/20$, $q=1/p$, $r=s=0$. The [previous spectral rule](../HEG2D-hierarchy/RESPONSE.md) uses $(5/3,1,-3/4,4)$. Both share the same map. The motion-only arm sets $a=0$.

| Starting state | vs reciprocal | vs spectral | vs motion only |
|---|---:|---:|---:|
| Neural 30, half | 104.85 ± 13.27 | 91.29 ± 12.18 | 0 |
| Neural 40, half | 83.47 ± 8.71 | 65.68 ± 7.25 | 0 |
| Neural 50, half | 46.24 ± 5.57 | 29.35 ± 4.02 | −0.51 ± 0.40 |
| Neural 30, full | 34.61 ± 6.51 | 19.39 ± 5.41 | 18.16 ± 4.33 |
| Neural 40, full | 25.97 ± 3.11 | 9.89 ± 1.98 | 15.86 ± 3.07 |
| Neural 50, full | 6.29 ± 1.11 | 0.04 ± 0.10 | 32.59 ± 3.60 |
| Plain 21 polarized at 5 | 3.65 ± 7.70 | 49.84 ± 12.20 | 774.31 ± 69.76 |
| Plain 26 balanced at 5 | 9.29 ± 8.45 | 54.40 ± 11.34 | 675.69 ± 77.03 |

The [primary contrasts](protocol.md) used directly sampled half-strength neural states and both plain states against reciprocal. The large midpoint gains mostly come from omitting an unsuitable term on deliberately weakened states. On the stronger 26/50 trial we recover the earlier spectral result. On plain states the difference from reciprocal is unresolved. The simpler two-feature response is often close. [Neural results](neural.json) and [plain results](plain.json) include gains over each starting wavefunction, pilot coefficients, weight diagnostics and split checks.
