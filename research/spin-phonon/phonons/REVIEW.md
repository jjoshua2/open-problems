# Independent review of the planar phonon coefficient

**Pass, conditional on the pinned sharp Gaussian minorants.** I found no gap requiring a change to the proof. The matrix move gives the needed factor of one half even at indefinite Hessians. The correlated block trial attains the same trace in the stated limits. The conclusion concerns the energy infimum and the split of the correction in sufficiently accurate states.

I reviewed [THEOREM.md](THEOREM.md) at SHA-256 `b4e1598d0491f0d89d3baafe9a61c730d918c408557ac16c9c8e4d62a9756354`. I checked the inputs in [RIGIDITY §§1–4](../../wigner-gaussian/RIGIDITY.md), [QUANTUM §1](../../wigner-gaussian/QUANTUM.md), [FORCE §1](../../wigner-followup/FORCE.md) and the local ball and tail argument in [POSITIVE-HESSIAN](../../wigner-followup/POSITIVE-HESSIAN.md) at `ae23b29ac5d9fa6d3348066ca3ba1cac2be8cb7f`. I also inspected the statement of [sharp_gaussian_minorants_with_construction](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/GaussianMinorants.lean) and the lattice and transform [definitions](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/Basic.lean). I did not rebuild Lean or verify the analytic certificate behind that input.

## Which classical facts carry over?

The pinned theorem has the required direct and dual contacts and nonnegative transform for every positive Gaussian parameter. For spacing $a=(4/3)^{1/4}$ take $\alpha=t/(\pi a^2)$. The two generator vectors have determinant one. The Fourier zero mode to subtract in each periodized matrix entry is $\widehat f(0)/N$. On the reference lattice Poisson gives $\widehat f(0)=f(0)+m(t)$, where $m$ is the sum of the noncentral Gaussians. Dropping only the direct origin keeps the regular self term. With $L(t)$ the total excess of all Gaussian rows, the positive matrix comparison gives $L(t)\ge0$ and

$$
 \int_0^\infty L(t)t^{-1/2}\,dt=2a\sqrt\pi\,ND .
$$

The subset bound in RIGIDITY controls deviations of either sign by separating the two sets of labels. The three scales control the nonnegative sum of $u(u-1)^2$ for $u=\exp[-t(r^2/a^2-1)]$. The small terms have total mass below the threshold for any remaining point at $r\le\sqrt2a$, and the terms near one must number six. This part uses only the minorant theorem. For fixed depth, reversing regular paths from a faulty site costs a bounded multiplicity by separation. Propagating orientation along shared edges gives errors $O_k(\epsilon_{\rm star})$ at depth $k$. Taking this error below both a shell margin and a tenth of $a$ forces agreement of paths to one site and rules out extra points by the covering radius $a/\sqrt3$. The shortest period condition excludes label repeats on each such fixed ball.

Write $\bar D=\mathbb E D$. In testing a finite lower limit, pass to a subsequence with bounded $\sqrt\ell\,\delta$. Then $\bar D\to0$ by positivity of both contributions. For $r>R$, integrating the Gaussian with weight $t^{1/2}$ up to $a^2/R^2$ gives at least $a^3r^{-3}\int_0^1u^{1/2}e^{-u}\,du$. The triangular contribution is $O(R^{-1})$ and the excess is $O(\bar D/R^2)$ by the integral above. Hence $A_i\to T$ in tagged probability. FORCE (F3) with $R=1$, $\tau=1/10$ has positive coefficient $39/640$, and proves $g_i\to0$ by tightness of $A_i$. This avoids summing bare gradients absolutely. For each exceptional label there are only boundedly many separated regular tags within a fixed distance. This transfers both conclusions to the whole neighborhood of a typical tag. No bound on the mean of the full singular $A_i$ was used.

## Sign, collisions and the number of differentiated terms

Use the notation of THEOREM with $P=p(M)$. At fixed $H>T$ and fixed polynomial the absolute block row and column sums of $P$ are bounded by $\sum_j|p_j|(8H)^j$. In particular $\|U\|_\infty=O_{p,H}(\epsilon)$ in the maximum site norm and $\|U\|_2=O_{p,H}(\|y\|_2)$. Two different fields enter the proof. The descent uses $U=CP^2 Cg$, while the integration by parts uses $F=CPCg$. Since $M$ is symmetric,

$$
 g^tU=\|PCg\|_2^2,\qquad U^tJU=y^tPMPy\le\|y\|_2^2 .
$$

The upper bound on $xp(x)^2$ suffices for negative eigenvalues too. Every changed image distance starts at $r\ge(2H)^{-1/3}$. Along the straight segment its pair Hessian changes by at most $O_{p,H}(\epsilon)r^{-3}$. The exact quadratic form counts each unordered label pair with all images once. In bounding the change via $|U_i-U_j|^2\le 2(|U_i|^2+|U_j|^2)$ the factor two affects only the remainder. The main Taylor cost is at most $\|y\|_2^2/2$. This proves (2) against the global reference even with arbitrarily close stationary labels.

For a row on which $C_i$ or its derivative is active, the sum of all coordinate derivatives in absolute norm is controlled by $O(A_i)$ for $g_i$ and $O(A_i^{4/3})$ for $A_i$ and the Hessian row. Each image pair has only two endpoints. Thus $\sum_s|\partial_s C_i|$ is uniformly bounded at fixed cutoffs. Applying the product rule to $C_i J_{ij} C_j$ bounds the summed derivative row, and symmetry bounds the column. Multiplication preserves these bounds for each fixed polynomial. Even at simultaneous collisions the affected rows are cut out in an open neighborhood and the other rows remain smooth.

When the derivative hits $g$, cyclicity gives $\mathrm{Tr}(CPCJ)=\mathrm{Tr}(PM)$. For the other terms one can enlarge the divergence contraction by summing the absolute derivatives over all coordinates. The outer cutoff then costs $O(\sum_i|y_i|)$, the polynomial costs $O(\sum_i|f_i|)$ by its derivative column bound, and the inner cutoff costs at most a constant times $2\epsilon$ per transitioning label by the ordinary column bound. Their expected per-site errors tend to zero by (2), bounded tagged convergence and vanishing transition probability. This is the essential control uniform in volume. The smooth periodic field allows weak integration by parts on $|\psi|^2$ for kinetic form states, with a factor two also for complex states. Cauchy–Schwarz extends over spin sums and mixtures.

## Which trace is recovered?

Periodizing the triangular Hessian gives the exact finite Hessian since copies of one label move together. The Gaussian comparison makes this Hessian positive semidefinite. Characters of the supercells $nA$ sample a dense set, and absolute summability gives $B(k)\succeq0$ everywhere.

Truncate only $J$. The normalized sum of discarded block norms is controlled in expectation by the tail above, including the diagonal losses. Telescoping any fixed power places a single discarded matrix between factors with bounded absolute row and column sums. Its normalized trace error is therefore uniformly small as $R$ grows. At fixed range, take a ball slightly larger than $(\deg q+1)R$ avoiding shells. Its good event suffices for every step of a closed walk, including the diagonal rows. The trace eliminates the common rotation. This proves (4) without presupposing a globally oriented sample or positivity of the finite-range truncation.

For fixed $s>0$ the function $(x_++s)^{-1/2}$ has a strictly positive margin in the polynomial constraint on the compact spectral interval. For each admissible approximant, first take the sequence limit and then let $\epsilon\downarrow0$ in the resulting inequality. Only afterwards improve the approximation and send $s\downarrow0$. On the nonnegative limiting spectrum $x/\sqrt{x+s}\le\sqrt{x}$, including zero modes. Equation (3) consequently gives $\liminf K\bar D\ge b^2/8$. Setting $X=\sqrt\ell\,\bar D$ and $Y=K/(2\sqrt\ell)$ gives $\liminf XY\ge b^2/16$. Thus $X+Y$ has lower limit at least $b/2$, and if the sum tends to $b/2$ then $(X-Y)^2\to0$.

An independent scale check uses $\int\mathrm{tr}\,B=T$. Since $h(v)\preceq2\widehat v\widehat v^t/|v|^3$, sixfold symmetry and $1-\cos\le2$ give $B\preceq2T I$. Consequently

$$
 \sqrt{T/2}< b < \sqrt{2T}.
$$

The lower inequality integrates $\sqrt{x}\ge x/\sqrt{2T}$ and the upper uses Cauchy–Schwarz on both branches. Both are strict by continuity, $B(0)=0$ and positive average trace. In particular the result strictly strengthens the preceding positive-Hessian coefficient.

## Matching upper bound and scope

The square construction has $M-N=O(\sqrt N)$ before deletion. The small linear strain costs $O(N^{-1/2})$ per site by the direct and reciprocal integral bounds in QUANTUM. Uniform exact-size deletion multiplies the off-diagonal per-site term by $(N-1)/(M-1)$ and preserves the self term. This leaves a deterministic choice with the required classical error and uniform separation. At fixed block size, even concentrated deletions spoil only $O_m(\sqrt N)$ sites. For compatible periods the Voronoi perimeter bound $4N/d$ controls the number of sites lost to the boundary even at unbounded aspect ratio.

Independent blocks have zero cross covariance, while their internal covariance is unrestricted. This requires the principal compression retaining the **full diagonal**. Compact even oscillator trials approximate the infimum also in null directions. At fixed block size their supports become disjoint between centers after scaling. Antisymmetrizing within either spin species preserves kinetic and potential expectations because distinct assignments have separated supports. Centering removes the entire linear term even for imperfect arrays. Uniform inverse-fourth-power sums make the remainder $O_{m,\gamma}(\ell^{-3/4})$ per site. The same fixed-range argument as for the trace, now using uniform packing, justifies the Hessian replacement in mean over blocks. Polynomial approximation of the square root applies to the actual positive compressions after proving their moment limits. This yields the matching $b/2$ in scaled units.

The physical conversion divides by $\ell^{3/2}=\pi^{3/4}r_s^{3/2}$. The proof establishes equality for diverging $r_s,d$ on compatible cells and on squares with $N/\ell\to\infty$. One can always impose this growth condition when choosing diagonal sequences to realize either thermodynamic-first limit. The square construction pays $O(\sqrt{\ell/N})$ after rescaling. One cannot use this estimate to claim equality along arbitrary slowly growing squares. The component limits $X,Y\to b/4$ require saturation, as ensured by scaled error $o(\ell^{-1/2})$ in these equality regimes. This review assumes the mean-zero periodic planar $1/r$ law with regular self term, Hartree kinetic energy, fixed spin counts and no prescribed total momentum. It gives no finite-density onset, finite benchmark certificate or long-range order theorem.
