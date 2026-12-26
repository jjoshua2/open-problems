# Pinned 91-electron crystal and local-energy audit

The scorer entry point is `jax:gamma91/jax91.py:build` with the NPZ
produced below. The instance is `HEG2D/triangular_91_P_91_0_40`.
Use JAX float64. The input is a batch of flattened Cartesian rows in
bohr. The outputs are determinant sign and log magnitude. Gamma specifies
the phase of an electron's boundary wrap. A pinned determinant can still
contain several total momenta.

From the HEG research root, use the actual model name in `day/data` for
`MODEL` and its corresponding pinned bank for `BANK`.

```bash
source gamma91/env.sh
research_cpu gamma91/build91.py
jax_cpu gamma91/test91.py --fit MODEL --bank work/day/BANK.npz \
  --save work/gamma91/MODEL.npz --json gamma91/data/parityMODEL.json
```

Build once. Omit `--bank` for five deterministic seed-911400 controls.
Omit `--fit` for the unfitted WCfm32 transfer. A new file is required for
`--save`. The test saves and reloads it before checking parity, so retain
the diagnostic JSON with its checkpoint hash and check `passed`. The
driver needs native libraries, SciPy and JAX. The standalone evaluator
needs only JAX, NumPy and the checkpoint.

## Construction

Lengths are in units of $r_s$. The cell $L$ has area $91\pi$ and
a 60-degree angle. The primitive rows are $C=U^{-1}L$ where
$U=((9,1),(-1,10))$. Each compact site Gaussian uses the true nearest
image at its backflow coordinate. Its quintic taper vanishes with two
derivatives at half the shortest period. An electron swap reverses the
determinant sign. Translation by a primitive row permutes the sites in
odd-length cycles because the quotient has order 91. Its sign is +1.

The mixed, dipole and quadrupole amplitudes remove repeated neighbours.
For each bond field $f_{ij}$ and channel weights $w_{ij,a}$ put
$S_{i,a}=\sum_j f_{ij} w_{ij,a}$. The contraction is

$$
D_{ab}=\sum_i S_{i,a}\cdot S_{i,b}
-\sum_{ij}|f_{ij}|^2 w_{ij,a} w_{ij,b}.
$$

This counts both neighbour orders and subtracts both ends of each
undirected bond. The two quadrupole components for $u=(x,y)$ are
$(x^2-y^2,2xy)/\sqrt{2}$. The like-spin cusp adds radial log slope
$40/3$ to the Pauli zero. The Fourier correction collapses interpolation
weights into one coefficient per sorted density product. Mode zero in
this encoding is a multiplicative one for two-leg terms. The exporter
checks reciprocal periodicity and momentum closure.

## Tests and limits

The audit differentiates the JAX log magnitude in bohr, sums 182 diagonal
Hessian elements by linearizing its gradient, and rescales to native
coordinates. The local kinetic energy in µHa per electron is
$-10^6(\Delta\log|\Psi|+|\nabla\log|\Psi||^2)/(2 N r_s^2)$ for
scaled derivatives. A separate neutral 2D Coulomb sum in bohr includes
both reciprocal signs, direct self images and the uniform background
with splitting parameters $3.65/L_{\rm bohr}$ and $5.75/L_{\rm bohr}$.
The test requires local energies within $10^{-4}$ µHa/e. It checks
a jittered lattice, swap, independent wraps, a primitive translation
and a short bond. A bank adds two draws and the largest absolute raw
kinetic balance. This last draw stresses nodal cancellation. Pointwise
checks cannot establish sampler mixing, compression or a score.

Two optional controls use distinct wavefunctions.

```bash
jax_cpu gamma91/test91.py --fit MODEL --rings 0
jax_cpu gamma91/test91.py --fit MODEL --rings 1
jax_cpu gamma91/test91.py --fit MODEL --cap -5.33203125 2.813186813186813 1.421875
```

The first two compare `transl91.project` with its native directional
derivatives and add a generic translation. They cannot export a
translated trial. The last specifies the ceiling, inverse width and
inner scale of the second gate. Its capped value for input $B$ is
$B-\log(1+\exp(\beta(B-B_0)))/\beta$. The reference subtracts the
zeroed gate from a rescaled native call and applies the chain rule to
its gradient and trace. A capped NPZ contains explicit `ceiling` and
`inner` fields. Its energy requires a new sample. The default export
leaves all gates unchanged.
