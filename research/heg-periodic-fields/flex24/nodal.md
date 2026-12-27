# Test the nodal tail with both probability laws

The sampler, trial and original two-error comparison were fixed at [the start](plan.md). This secondary study was specified while A3 was running, before the new tail sampling. The older two Refit studies motivated the size law. These are research estimates at $r_s=31$, all spins up.

## A bridge with a kinetic identity

Use $K=10^6/(2Nr_s^2)$ in µHa/e on coordinates scaled by $r_s$. Write $E,T$ for local energy and local kinetic energy, $q=|\nabla\log|\psi||^2$, $B=T-Kq$, $x=q/N$, $a=1+x/3$. Let $p$ be normalized physical density and $g=ap/Z$ the normalized guide. The unknown ratio is $Z=\langle a\rangle_p$. Gradient sampling downweights large x on reweighting. Direct B has no finite second moment at a regular node.

For each twist and repetition take equal numbers of draws from p and g. Put $u=Z/(Z+a)$ and let brackets without subscript indicate the average over the two equally weighted sources. Solve $\langle u\rangle=1/2$, monotonically in $\log Z$. At the population root twice u is the Radon–Nikodym derivative of p with respect to the mixture. For a physical mean use $\hat F=2\langle u F\rangle$. Algebra at the sample root gives

$$
2\langle u a\rangle=Z,\qquad
\hat B=\hat T-3KN(Z-1).
$$

This uses the known ratio of the two **unnormalized** densities. It never enforces $\langle B\rangle_p=0$. A kinetic failure can therefore remain visible. The bridge controls the $q$ pole, since $u q$ stays finite. A common sampling bias in both sources is possible. The partition in [the earlier study](../motion/kinetic-results.md) takes a different approach using a fixed split.

Within each source remove one chain at a time and recompute the root and every observable. Keep source masses fixed regardless of the deletion. Sum the independent jackknife covariances, then combine separate repetitions and twists with equal weights. For lag and block errors the linearized influences of the log norm and each estimated mean are

$$
I_z=-\frac{u-1/2}{h},\qquad
I_F=2u(F-\hat F)+2\langle u(1-u)(F-\hat F)\rangle I_z,\qquad h=\langle u(1-u)\rangle.
$$

Center each influence inside its own source when estimating serial correlation. The same chain sets enter direct, bridge, guide and partition estimates. Do not pool these as independent observations.

## Surface probability and a held-out prediction

At a regular real node with unit normal distance d in the full scaled configuration space, $\psi=d\,\partial_n\psi+O(d^2)$, $q=d^{-2}+O(d^{-1})$. Both sides of the zero contribute. For the **fluid** with no signed translation integral,

$$
P_p(x>s)\sim C_N s^{-3/2},\qquad
C_N=\frac{2}{3N^{3/2}}\frac{\int_{\psi=0}|\partial_n\psi|^2\,dS}{\int\psi^2\,dX}.
$$

This local argument assumes negligible competing singularities and a smooth surface with a finite integral. A coalescence subset or a multiple zero need not obey the regular-point expansion. The unweighted guide tail should fall as $s^{-1/2}$. In particular if $P_p(x>s)=C s^{-3/2}(1+b/s+o(1/s))$, then

$$
H(s)=s^{3/2}P_p(x>s),\qquad D(s)=\frac{\sqrt{s}}3\langle x\,1_{x>s}\rangle_p,\qquad
D(s)=C(1+5b/(9s)+o(1/s)).
$$

Use $E[x1_{x>s}]=sP(x>s)+\int_s^\infty P(x>v)\,dv$ to obtain the last line. The $1/s$ correction is a working hypothesis. Neither the leading nor the corrected law is exact at finite s. In the original guide the raw occupancy is $(H(s)/s^{3/2}+D(s)/\sqrt{s})/Z$.

**Test protocol.** Report s of 15, 30, 60, 120 and 240. For each trial use repetitions 0 and 1 at 30 to predict $H(120)$ on repetitions 2 and 3, equally averaging twists. Compare the constant prediction $H(30)$ with

$$
H(s')\approx H(s)+\frac94(1-s/s')[D(s)-H(s)].
$$

Propagate the covariance of H and D through the prediction. If the surface integral divided by normalization grows as N, then $C_N\propto N^{-1/2}$. For the size test transport both Refit64 predictions to Refit128 with factor $1/\sqrt{2}$, alongside the constant-size alternative. Use the same held-out target. These are dependent checks. Report residuals without selecting a new law from them. A difference between Refit and Flex is also a change of the state. No thermodynamic or phase claim follows from a tail exponent.
