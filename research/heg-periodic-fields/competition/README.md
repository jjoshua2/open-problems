# Crowding, mixed backflow and competing spin states

[Phase comparison at 30–33](phase.md) · [Portable correction](candidate.py) · [JAX checks and cube](adcheck.py) · [Run sequence](replay.sh)

Two different corrections worked on the best available large parents. Energy units are µHa per electron. Positive savings mean lower energy than the indicated parent. Independent test chains use the original parent's sampling distribution. Fresh chains sample the candidate with the kinetic guide and measure the paired change back to the parent.

| Cell | Parent | Correction | Test saving | Fresh paired saving | Fresh energy |
|---|---|---|---:|---:|---:|
| 2D 74/30 | mixS74 | [Crowding](data/projectmixS74.json) | .398 ± .066 | **.509 ± .078** | [−31908.52 ± 1.45](data/directmixS74.json) |
| 2D 114/30 | slopeS114 | [Crowding](data/projectslopeS114.json) | .480 ± .092 | **.528 ± .077** | [−31895.22 ± 2.06](data/directslopeS114.json) |
| 3D 54/90 | slopeB90 | [Mixed backflow](data/projectslopeB90.json) | .792 ± .201 | **.582 ± .119** | [−8465.84 ± .67](data/directslopeB90.json) |

All three are research candidates. Each fresh sample uses 12 independent chains of 544 saves with burn-in 3,400 and spacing 6. Chain jackknife errors exclude optimization and mixing bias. The guide is proportional to $(c+T_{JF})|\psi|^2$ with $c$ set from the parent. Effective weight fractions are .976, .980 and .976, respectively. The two halves of absolute energy differ by 1.83, −2.10 and −2.26 standard errors. All six paired half estimates were positive. The first-minus-second differences in savings were .136 ± .187, .128 ± .232 and −.163 ± .271. This supports the relative gains while the absolute warnings remain. [74 splits](data/splitsmixS74.json) · [114 splits](data/splitsslopeS114.json) · [54 splits](data/splitsslopeB90.json)

[Paired estimates](validate.py) on the two positive amplitude changes use the identity
$$
E[\psi e^u]=\langle e^{2u}(E_L[\psi]+K|\nabla u|^2)\rangle_{\psi^2}/\langle e^{2u}\rangle_{\psi^2}.
$$
Here $\psi$ is the candidate and $u$ takes it back to the parent. The noisier direct-local-energy estimates give .763 ± .121 and .408 ± .149. In 3D the determinant changed sign on .169% of guide samples. We evaluate the old signed state and its local energy explicitly. There is no positive-log assumption across those nodes.

## What the added scalar measures

Use the existing smoothed Padé field $h_{ij}$ with core .30, define $w_{ij}=|h_{ij}|^2$, $c_i=\sum_j w_{ij}$ and take
$$
C=\sum_i c_i^2-2\sum_{i<j} w_{ij}^2
 =\sum_i\sum_{j\ne k} w_{ij} w_{ik}.
$$
The diagonal is removed. A single close pair gives zero. The new term penalizes simultaneous strong neighbors even when their vector fields cancel. Add $a\sum_{i<j} w+b\sum_{i<j}w^2+\lambda C$ inside the existing outer asinh, along with its induced changes to the old coefficients. The **full** evaluator includes those changes. The gate is global, so strict size consistency of the gated layer remains open.

The fitted $\lambda$ values were −.02682 and −.03689. The two steep pair controls alone saved .004 ± .009 and .007 ± .009. The measured increments beyond both controls were .394 ± .067 and .473 ± .092. Adding a fourth-power vector term together with crowding gave total savings .413 ± .057 and .450 ± .102. The second nonlinear term has no consistent advantage here.

On moving one particle let $d$ be the change of the incident weights with the moved component initially zero. Set $d_i=\sum_{j\ne i}d_j$ for the change of the row sums. Then
$$
\Delta C=d\cdot(2c+d)-2\sum_{j\ne i}(w'_{ij}-w_{ij})(w'_{ij}+w_{ij}).
$$
The incremental cost for this term is linear and adds one vector of length $N$. The full reciprocal update also depends on the number of modes and the determinant has its own cost.

## A transferable coefficient and its limits

With centered score vector $O$, let $G=K\langle\nabla O\cdot\nabla O^T\rangle$, $b=\operatorname{cov}(O,E_L)$ and $M=G+.012\operatorname{diag}(G)$. Minimizing the gradient-metric approximation $2b^Td+d^TMd$ with one new column at unit strength induces the direction $P=(-M_{oo}^{-1}M_{on},1)^T$ where the old columns include both pair controls. The scalar optimum in this approximation is
$$
\lambda_*=-\frac{P^Tb}{P^TMP}.
$$
The same formula applies in either dimension. It depends on the parent and the sampling measure. A projected force can have the opposite sign to an unprojected force. Training all old amplitudes on a short bank added enough noise to lose 2.64 ± .60, .96 ± .43 and .36 ± .09 relative to the respective parents. The projection keeps only changes induced by the new direction.

[Coefficient transplant](coefficient.py) applies the scalar from 74 to the compensated direction computed at 114, saving [.427 ± .066](data/coefficientslopeS114.json). The reverse saves [.429 ± .094](data/coefficientmixS74.json). A retrospective common value of −1/32 gives .418 ± .079, .458 ± .077 and [.084 ± .030 in 3D](data/coefficientslopeB90.json). This transfers one scalar. It still uses destination geometry. No evidence identifies −1/32 as an exact constant.

## Change in the determinant

The 3D displacement increments are $-.10116 G_i+.13127 R_i+.003793 P_i$ in scaled coordinates, with $R$ the squared-radius Gaussian vector. Keep the parent polynomial and other backflow. Fit a signed tangent and include the compensating amplitude from the mixed block. With nodal block $B$, signed force $r$, mixed block $D$ and amplitude metric $M$, the effective nodal block is $B-D^TM^{-1}D$. The amplitude increment is $-M^{-1}D\,t$ for nodal step $t$. [localfit.py](localfit.py) uses a normalized ridge and caps. The compensator alone cost .079 ± .087 on the 3D test. The joint changes on 74 and 114 gave .146 ± .252 and −.008 ± .254. The proposed universal 1.84 sign change is not imposed.

A separate [full-fit comparison](data/fitmixS74.json) tests a seven-dimensional generalized Ritz solve after eliminating other amplitudes. Relative to the corresponding projected metric solve the differences were −.007, −.008 and −.001 at 74, [114](data/fitslopeS114.json) and [54](data/fitslopeB90.json). The Ritz solve represents a linear state space. Reapplying a step through the nonlinear gate is an approximation. No general verdict about the full Hessian follows from these short fits.

## Use and verification

From the research root use the Python path in [replay.sh](replay.sh). For 2D call `candidate.make_square(74, xp)` or `candidate.make_square(114, xp)` on coordinates in bohr with NumPy or float64 JAX. For 3D call `adcheck.cube("slopeB90", updated=True)` on **scaled** coordinates in units of $r_s$. Each returns a function producing sign and log magnitude. [Native analytic crowding derivatives](crowd.h) and [mixed backflow](flow_build.py) are included.

Independent JAX float64 gradients and traces agree with native local kinetics to within $4\times10^{-11}$ on three configurations per state for the five previous models and all three new ones. See [74](data/addirectmixS74.json), [114](data/addirectslopeS114.json) and [54](data/addirectslopeB90.json). The incremental tests compare 60 trial and 40 committed changes per state, with maximum log-ratio error below $8\times10^{-14}$. These are pointwise checks. An earlier 2D validation attempt accidentally activated a backflow coefficient from a reused parameter slot. Those runs were discarded. Validation explicitly clears all three slots on amplitude-only candidates and checks every saved sign.

Use `bash competition/replay.sh --parents` for a full rebuild including previous banks, or omit the flag if earlier builds and banks are available. The new stages use the existing native stack, SciPy, NumPy and CPU JAX. Scripts record coefficients, seeds, overlap diagnostics and errors. Raw chains and compiled libraries stay outside the repository. No competition submissions were changed.
