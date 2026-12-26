# Comparing guided and projected estimates

[Registered decisions](plan.md) · [Sampling](replay.sh) · [Analysis](readout.sh)

For a fixed real scaled-coordinate state write $K=10^6/(2Nr_s^2)$, $T_L=-K\Delta\psi/\psi$ and $E_L=T_L+10^6 V_{\mathrm{Ewald}}/(N r_s)$ in µHa/e. Both trials are fully polarized and measured at twists 10 and 11 separately. At each final twist the fluid and translation-projected crystal use independent random streams. There is no spin rotation or twist interchange here.

## Sampling

1. The [fluid guide](../grid/umbrella.md) uses $\pi\propto\psi^2(1+|\nabla\log|\psi||^2/c)$, $c=3N$. The weight is the reciprocal of the factor in parentheses. In the kinetic check, the weighted gradient-square singularity is bounded by $Kc$. The guide targets the same physical expectation with a different distribution of draws.
2. The [crystal proposal](../grid/bounded.md) uses a pinned configuration plus a shift. With probability .65, pin the midpoint of the two wavefunctions and use a wrapped Gaussian shift. Otherwise pin a randomly chosen endpoint and use a uniform shift. Write $M,L,R$ for the midpoint and endpoint amplitudes and $g$ for the Gaussian density relative to uniform measure. The signed weight is
$$
 w=LR/[.65gM^2+.175(L^2+R^2)].
$$
Use the average of the two endpoint local energies for $E_L$. The kinetic residual uses the average of the endpoint local kinetics minus the product of the two logarithmic gradients times K. The bound $|w|\le1/.35$ follows from $2|LR|\le L^2+R^2$. Neither the relative weight nor the local energy is bounded by this argument.

The conventional estimator on the same crystal coordinates draws its shift and anchor independently. Its shift probability in [sample2](../day/sample2.py) omits a normalizing factor. To compare the two integrals before dividing, put $b=2\pi\sigma^2/|\det C|$ with $\sigma^2=2/(Np_0)$, orbital precision $p_0$ and primitive shift basis $C$. The conventional weight is $1/b$ times the weight relative to uniform measure. The paired differences $w-bw_{old}$ and $w(E_L+30956)-bw_{old}(E_{old}+30956)$ have zero expectation. The fixed offset reduces cancellation noise. These checks can detect a relative normalization error that disappears from both energy ratios.

## Smooth changes with projection

Only the Fourier log amplitude changes. For each phase let $J$ be the proposed change, independent of global translation, symmetric and periodic. Then translation projection commutes with multiplication by $e^J$. Apply the product rule, integrate the cross term once on the torus and cancel the Laplacian of J. With $\Phi$ the real projected state,
$$
 \langle e^J\Phi,H e^J\Phi\rangle
 =\int e^{2J}\big[\Phi H\Phi+K\Phi^2|\nabla J|^2\big].
$$
The real periodic products also hold for antiperiodic boundary signs. Thus each estimator uses weights $we^{2J}$ and values $E_L+K|\nabla J|^2$. The identity only applies here because all nodal and spin parameters are fixed. A change in a determinant requires its own test. The same pinned or guide data enter both ratios, so errors are paired.

Fit no new Fourier parameters on the holdouts. For a given phase and N, form $y_i=S_i/\sqrt{r_i}$ from the [previous Smooth coefficients](../grid/shrink.py) at $r_i=30,31,32,33$. With rows $X_i=(1,r_i-r_*)$, take $h=(1,0)(X^TX)^{-1}X^T$. The pooled vector is $\sqrt{r_*}\sum_i h_i y_i$. Remove the target row by setting its weight to zero and dividing the other weights by $1-h_*$. The second rule is a leave-out predictor for the Fourier terms alone. Both reproduce an affine y exactly. At 31 the full weights are $(4,3,2,1)/10$ and the omitted weights are $(4,0,2,1)/7$. For independent homogeneous coefficient noise the variance factor is $\sum_i h_i^2=.3$. This is a statistical model. The fits share ancestors, their noise can differ and the optimal density dependence can curve.

## Uncertainty

[stats31.py](stats31.py) deletes one complete chain at a time inside each job, redoing all ratios jointly. The reported SE is the population standard deviation of these replicates times $\sqrt{m-1}$ for m chains. Each term in a linear combination of ratios contributes its own influence $(a-\bar R b)/\bar b$ where $a,b$ are the per-draw numerator and denominator and $\bar R$ is the full ratio. Use that sum for lag and nonoverlapping block checks. Compare even and odd starts and paired time halves, with a separate ratio within each half. Combine independent jobs with fixed equal weights within each twist and across twists. Combine variances with squared weights. Reported errors condition on the trained states and sampling protocol. Comparing two upper bounds does not bound the true gap.

[control.py](control.py) tests a real signed periodic wavefunction $\sin u+1.8\sin(2u)\cos x$. Its x projection is $\sin u$. The control uses $V=.8\cos(2u)$, $J=.37\cos(2u)$, $K=1$ and a normalized shift density $1+.55\cos h$. It checks both kinetic identities, absolute projection normalization, and the changed energy against a separate gradient-square integral. It also tests invalid estimators and deliberately creates a chain whose deletion leaves negative normalization.

## Directly fitting the projected forces

The exploratory alternative uses more data. Let $O$ contain all 882 density functions and let $J=d^TO$. The gradient at zero is $2f=2\,\mathrm{Cov}(O,E_L)$, evaluated within each twist with signed translation weights on the crystal. Average the two forces equally. Approximate the quadratic energy change by $2f^Td+d^TGd$, where $G_{ij}=K\langle\nabla O_i\cdot\nabla O_j\rangle$. This kinetic metric is positive in the population. It omits curvature involving local energy fluctuations. For numerical stability put $H=G+\lambda\,\mathrm{diag}(G)$ and $R=H^{-1}$. Fix $\lambda=.05$ plus any correction needed to lift the smallest eigenvalue of the diagonally normalized G to zero before damping. Estimate G on 24 evenly spaced draws per chain per twist from T. Evaluate all feature values with [a separate Fourier kernel](values.cpp), comparing with the full gradient implementation at every metric sample.

Let $f_i$ be the three independent force estimates from W,X,Y. The direction is $d=-R\bar f$. Estimating the linear gain with $\bar f^TR\bar f$ would recycle fitting noise. Instead use

$$
 A=\frac{1}{6}\sum_{i\ne j} f_i^TRf_j,\qquad
 a=\max(0,\min(1,A/(d^TGd),.15/\mathrm{sd}_T(O^Td))).
$$

Conditionally on R, independent unbiased forces with common expectation f give $\mathbb{E} A=f^TRf$. This is an expectation for a signal estimate. It cannot guarantee improvement from the realized direction, especially with self-normalized projection ratios or a noisy metric. The chosen a approximately maximizes $2aA-a^2 d^TGd$ with upper bounds. Compare the resulting Cross amplitude against D, unshrunk Full, Smooth and Pool on independent Z and the guided batches. Z was part of the old D energy estimate. No Z rows set the step. W, X and Y all used D and entered that older energy as well.
