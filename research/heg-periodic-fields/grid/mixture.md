# Three displacements for a finite-variance kinetic check

A simple fermion node has $p=|\Psi|^2\propto d^2$ at normal distance $d$. Write $g=\nabla\log|\Psi|$ and $K=10^6/(2Nr_s^2)$ in scaled coordinates. The integration by parts diagnostic $R=T_L-K|g|^2$ has zero mean, but $R$ can behave as $-K/d^2$. Its second moment then contains $\int dd/d^2$. A conventional standard error on the raw residual can miss a large, rare negative tail. The bounded test in day/sample2.py uses a different zero-integral identity. Here we target the original R itself.

Take $a_0=0$, $a_1=h u$ and $a_2=h(u+\sqrt3 v)/2$ with fresh independent standard normal vectors u and v of dimension $2N$ per saved X and $h=.043$. Conditional on these offsets, the equal mixture of the three translated distributions is $m(y)=\sum_j p(y-a_j)/3$. With $X\sim p$, use all three proposals $Y_i=X+a_i$ and return

$$
 M_F(X)=\sum_{i=0}^2
 \frac{p(X+a_i)}{\sum_{j=0}^2 p(X+a_i-a_j)} F(X+a_i).
$$

Changing variables separately in each summand gives $E_p M_F=E_p F$ for any integrable periodic F. This is conditional averaging over the mixture component, without resampling the Markov chain. Keep $M_1-1$ as a check. For R use the raw mean of $M_R$. The three weights need not sum to one at a given X. On a crystal this checks the pinned distribution only.

For fixed offsets the second moment is bounded by $3\int (p F)^2/\sum_j p(y-a_j)\,dy$ for normalized p. For a smooth simple node $p R$ remains bounded. Near a transverse common zero of three shifted states the denominator is quadratic in three normal coordinates. The radial integral is then locally finite. Two shifts alone would give a logarithmic singularity at a transverse intersection. This is a local argument. Coincident constraints, poor overlap and other singularities still deserve checks. [Code](mixture.py) verifies the identity on a periodic sine grid, compares both energy and kinetic estimates and retains the paired changes and tail quantiles. These checks share saved configurations with the reported energies.

In the auxiliary energy and kinetic shift columns, subtract the observed reference mean times $M_1-1$. This reduces noise at the price of a small possible same-sample centering bias. Neither the raw nor the displaced residual uses this centering.
