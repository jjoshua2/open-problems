# A symmetric gradient control when the zeros move

Use two real trial functions $a$ and $b$ in the same twisted sector, with the same potential. The kinetic coefficient $K$ includes the per-electron divisor, the conversion to µHa and the inverse squared scale of the coordinates. Let $R^2=a^2+b^2$, $p=a^2/R^2$, $q=b^2/R^2$ and $g_a=\nabla\log|a|$. An arbitrary fixed rescaling of $b$ is allowed. Write $a=R\cos\theta$, $b=R\sin\theta$ locally. No branch of the angle is needed.

$$P=K|\nabla\theta|^2=K\frac{|a\nabla b-b\nabla a|^2}{R^4}=Kpq|g_a-g_b|^2.$$

Projecting $H(R\cos\theta), H(R\sin\theta)$ along the radial direction gives $E_R=pE_a+qE_b-P$, where $E_i=Hi/i$ here denotes the local energy. In the weak form, integration by parts gives

$$\langle a,Ha\rangle=\int R^2[pE_R+K|\nabla\cos\theta|^2]
=\int R^2[p(pE_a+qE_b)-(p-q)P].$$

For $b$ exchange $p,q$ and change the correction sign. The new estimators sum to the original total numerator pointwise. At a shared node one can define them almost everywhere by limits in the integrated expression. Indeed $R^2P\le K(|\nabla a|^2+|\nabla b|^2)$. This controls the mean for finite-energy states. The second moment can be problematic for ordinary $R^2$ sampling, especially near a crossing. Inspect it under gradient guiding as well.

An independent control subtracts $\int ab(E_a-E_b)/\sqrt{\int a^2\int b^2}=0$ by Hermiticity from the original difference. Keep the signs. Choose the same sign convention for the orbitals. The variance can grow if the states have negative overlap. This signed control is older than the present symmetric one.

## Two laws

Draw from $h_a=a^2(1+\gamma_a|g_a|^2/C)$ and $h_b=b^2(1+\gamma_b|g_b|^2/C)$ separately. The physical gradients above are in scaled coordinates. Use $C=3N$ and $\gamma=0$ or 1. Fix the relative log scale on an independent pilot. With $D=h_a+h_b$, the ratio of guide normalizations is
$$z=\frac{\langle h_b/D\rangle_{h_a}}{\langle h_a/D\rangle_{h_b}}.$$
For any integrand $F$ use $\langle F/D\rangle_{h_a}+z\langle F/D\rangle_{h_b}$, proportional to its integral. Apply this to both energy numerators, the signed control and the two physical normalizations. Recompute $z$ and all ratios after deleting each chain within each source. For autocorrelations and blocks differentiate the entire reduction, including $z$. The raw difference, signed control and symmetric estimates use the same draws. Never count them as three replications. The independent spinless 1D torus check has displaced nodes and uses direct Dirichlet integration for truth.

The previous local-energy-only bridge in [bridge21.py](bridge21.py) gave a nearly unresolved star gain despite overlaps around .99992. Compare its output, the Hermitian control and the symmetric reduction on the same saved banks. Treat improvements seen on those sets as selection results and repeat with fresh independent drawings.
