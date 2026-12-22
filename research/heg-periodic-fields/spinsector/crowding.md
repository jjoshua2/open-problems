# The origin and limits of −1/32

[Fit](crowding.py) · [Trial wavefunctions](trials.py) · [Fresh sampling](fresh.py) · [JAX comparison](verify.py)

Use $w_{ij}=|h^P_{ij}|^2$ and $C=\sum_i(\sum_{j\ne i}w_{ij})^2-2\sum_{i<j}w_{ij}^2$. The factor 2 follows exactly from removing repeated neighbors. For the remaining coefficient there is a variational equation. A universal numerical value would require extra input. Even $h^P\mapsto a h^P$ rescales $C$ by $a^4$, so keeping the wavefunction fixed requires $\lambda\mapsto\lambda/a^4$. The parent, definition of the gate and space allowed to relax also matter.

Let $U$ be the old argument of $L=\operatorname{asinh}$, $v$ the centered crowding feature with compensations, and $u=L(U+\lambda v)-L(U)$. Write $K=5\times10^5/(Nr_s^2)$ and average with $e^{2u}|\psi_0|^2$. Integration by parts in the Rayleigh quotient with common nodes gives

$$
0=\tfrac12 E'(\lambda)
=\operatorname{cov}_\lambda(E_L^0+K|\nabla u|^2,\dot u)
+K\langle\nabla u\cdot\nabla\dot u\rangle_\lambda .
$$

At zero set $A=L'(U)v$, $b=\operatorname{cov}(E_L^0,A)$ and $G=K\langle|\nabla A|^2\rangle$. The exact half-curvature on this path is

$$
G+2\operatorname{cov}(E_L^0,(A-\langle A\rangle)^2)
+\operatorname{cov}(E_L^0,L''(U)v^2).
$$

The stable kinetic estimate is $-b/G$. For a vector of functions the corresponding approximation is $-G^{-1}b$. Eliminate nuisance directions by solving for their induced changes before forming the ratio. The code uses a diagonal ridge .012 times the kinetic diagonal, first eliminating the inherited directions, then the matched pair columns $\sum_{i<j}w_{ij}$ and $\sum_{i<j}w_{ij}^2$. The difference of the two compensated solutions divided by the fitted scalar coefficient defines the path $v$. We then minimize the actual one-dimensional reweighted quotient along that direction from the parent. Derivatives at zero are checked against differences. These are conditional optima.

| Parent | Regularized | Exact path minimum on train | Minimum on test, diagnostic only | Test saving of train minimum over −1/32 |
|---|---:|---:|---:|---:|
| [74/30](data/scalarmixS74.json) | −.02682 | −.03963 | −.03746 | .010 ± .023 |
| [114/30](data/scalarslopeS114.json) | −.03689 | −.05064 | −.04167 | .008 ± .052 |
| [54/90](data/scalarslopeB90.json) | −.01559 | −.03404 | −.04315 | .003 ± .003 |
| [54/90 with mixed backflow and envelope refit](data/scalardirectslopeB90.json) | −.03619 | −.07700 | −.07691 | .113 ± .088 |

Ridge alone moves the first row from −.03752 to −.01413 over 0 to .05. Mean test slopes of the gate are .964 and .912 in the two squares. Their ratio 1.06 cannot explain a raw coefficient ratio of 1.38 by itself. Density, dimension and size are not independently swept here. The energy is locally flat enough to make the earlier fraction useful as a rough starting point. We found no derivation selecting it.

## More improvement from the radial shape

Use $w=\exp(-2t_6/1.5^2)$ with the same pair controls. The held-out improvements **beyond each kernel's pair controls** in the two squares were .693 ± .124 and .709 ± .097, versus .394 ± .067 and .473 ± .092 for the Padé square. Adding the Gaussian after the Padé scalar and both sets of pairs gave .330 ± .077 and .249 ± .057. These screens selected the Gaussian for fresh tests. The following gains are for the entire frozen update. Units are µHa/e.

| Cell | New scalar | Coefficient | Fresh paired gain vs parent | Gain vs prior Padé package | Fresh absolute energy |
|---|---|---:|---:|---:|---:|
| [74/30](data/freshmixS74.json) | Gaussian | −.08938 | .643 ± .086 | .141 ± .080 | −31906.55 ± 2.01 |
| [114/30](data/freshslopeS114.json) | Gaussian | −.08368 | .580 ± .068 | .153 ± .076 | −31896.70 ± 1.47 |
| [54/90](data/freshdirectslopeB90.json) | Padé square | −.03619 | .101 ± .029 over mixed backflow | — | −8467.40 ± .80 |

The 74 kinetic difference is +34.03 ± 13.90 and the 114 start split is −2.34 SE. All fresh comparisons use 12 chains of 464 saves with burn 2750, stride 6 and the previous total kinetic guide. Reverse IBP weights have effective fractions over .97. Absolute energies warrant repeats. A single square does not establish a clear advantage over the previous package. The fresh 3D calculation tests the regularized joint update, not the exploratory path minimum. In all three cases [JAX](data/adfreshmixS74.json) and the native implementation agree on three configurations per system to under $3\times10^{-11}$ µHa/e kinetic difference. The outer cache agreed to under $8\times10^{-14}$ in log change on sequential moves. The outer global gate remains a limitation for size consistency.
