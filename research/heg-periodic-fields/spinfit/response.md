# How much of the spin quadrupole follows from lower wavevectors?

We can predict much of the previously unexplained spin anisotropy at wavevectors where the free sea has exactly zero twist contrast. These tests use the earlier [120 and 64 electron samples](../spectra/README.md). The wavevector bands, overall contrasts and several component values were known before developing the model. Treat the stream split as an out-of-fit check on an exploratory model. A new cell or independent twist family would be a stronger test.

## A first-principles transfer matrix

Let $X$ contain all 133 distinct positive-half modes $|\rho_s(q)|^2/N$ with $0<q r_s<3$ in the 120 cell. Let $Y$ contain the high-wavevector contributions to the complex bond quadrupole defined [here](../spectra/README.md#a-cubic-angular-response-and-its-failure-at-high-wavevector). Tilt the **log amplitude** by $a^T X$. Differentiating the normalized expectation exactly at zero gives

$$
d\langle X\rangle=2C_{XX} da,\qquad
d\langle Y\rangle=2 C_{YX} da.
$$

Eliminating the unknown perturbation gives

$$
\boxed{\delta Y\simeq C_{YX}C_{XX}^{-1}\delta X.}
$$

The identity is exact to first order for this exponential family on nonsingular modes. Applying it to a finite change of boundary twist, which also changes the determinant, is a physical hypothesis. Equivalent algebra gives the linear least-squares prediction with the minimum residual variance. No fit to the target high-wavevector difference is required. Estimate both covariance blocks **within each twist** before pooling. Including between-twist mean shifts would feed part of the answer back into the predictor.

### What survives a second stream?

For $r_s=32$, freeze the matrix using first-stream configurations. The [second stream](data/suscept.json) measures the imaginary 11−01 contrast. All numbers in the next table are multiplied by 1,000. Errors in the last column combine the second-stream paired residual with a first-stream delete-one-chain-group jackknife.

| Band | Observed | From measured low modes | Residual |
|---|---:|---:|---:|
| 3–9 | −0.959 ± 0.199 | −0.717 | −0.242 ± 0.190 |
| 3–3.6 | −1.032 ± 0.180 | −0.879 | −0.152 ± 0.172 |
| 3.6–4.2 | −0.012 ± 0.051 | +0.069 | −0.081 ± 0.052 |
| 4.2–9 | +0.084 ± 0.033 | +0.093 | −0.009 ± 0.044 |

We can eliminate the measured twist difference as an input too. Take the first-stream radial ratio $R=\langle S_s\rangle_{band}/\langle S_0\rangle_{band}$ and set $\delta X=R^3\delta S_0$ as in the previous cubic hypothesis. That gives **−0.989 ± 0.072** for 3–9 without using any second-stream measurements. The free prediction alone is exactly zero in this band. In the real component, this gives +0.071 against +0.293 ± 0.228. The agreement of the imaginary total is better than the agreement in every component. Ridge 0.25 lowers the predicted imaginary magnitude to 0.698. The bare response is the reference.

Keeping the same 32 matrix and changing the radial inputs to the density in question gives the following 11−10 check. Errors in differences include the shared target radial estimate and uncertainty in the matrix. The 10 and 20 runs used transferred trial parameters. The 32 repeat uses its own radial inputs for this particular test.

| Density | Cubic + matrix | Observed | Observed minus predicted |
|---|---:|---:|---:|
| 10 | −0.530 | −0.477 | +0.053 ± 0.274 |
| 20 | −0.620 | −0.581 | +0.039 ± 0.153 |
| 32 | −0.677 | −0.283 | +0.394 ± 0.212 |

[Implementation](suscept.py) · [All components, ridges and uncertainties](data/suscept.json)

### What the charge hole explains

For the distinct-pair densities define $p_s(r)=g_s(r)/g_c(r)$ where $g_c>0$. This is the conditional mean spin product. With Fourier coefficients of $g_c$ given by $(S_c-1)/N$ and $(N-1)/N$ at zero, multiplication by $g_c$ is a convolution $H$. Use even modes, include zero, and approximate the variation of $p_s$ by low modes alone. Then

$$
\delta S_H \approx H_{HL}H_{LL}^{-1}\delta S_L.
$$

The subscript H denotes frequencies above the cutoff. The fixed zero-mode contrast enforces the spin count. The [geometry calculation](mixing.py) estimates charge coefficients through 9 and sets higher coefficients to zero. With cutoff 3 and the first stream's charge spectrum, the two predicted 11−01 tails are −0.648 and −0.573 in the same units. The latter compares to −0.959. Using 2.5 instead gives −0.502 on the repeat. The 3.25 sensitivity row includes some target modes among its inputs and is unsuitable as an independent forecast.

Relaxing the fixed charge assumption adds $\delta H\,p_s$ at high modes and subtracts its propagation from the observed low modes. The [first-order correction](conditional.py) is −0.005 ± 0.020 and −0.002 ± 0.017. The changes in the charge distribution across twists explain little of the remaining contrast in this approximation. See the [first](data/conditional145100000.json) and [second](data/conditional146100000.json) calculations. These errors condition on the estimated reference.

## Density transfer through the melting window

The 64-electron half-twist permits reflection about $-\pi/6$. For an odd observable $O$, use its symmetry average over the two configurations, multiplying by $(A^2-B^2)/(A^2+B^2)$ where $B$ is the reflected determinant state. Products of two odd observables are even and need no such multiplier. This distinction is essential in estimating the covariance.

[Fit the odd-mode response](transfer64.py) on the first eight 32 chains. Freeze it, use the remaining eight at 32 and all sixteen at each other density. Below are imaginary contributions to the single-state spin quadrupole in thousandths. The 3.6–4.2 band contains the triangular reciprocal peak. The uncertainty on residuals includes the training jackknife and paired validation error.

| Density | 3–9 observed | 3–9 predicted | 3.6–4.2 observed | 3.6–4.2 predicted | Peak-band residual |
|---|---:|---:|---:|---:|---:|
| 30 | −0.930 | −1.013 | +0.128 ± 0.024 | +0.133 | −0.005 ± 0.036 |
| 31 | −0.718 | −0.936 | +0.107 ± 0.026 | +0.105 | +0.002 ± 0.037 |
| 32 | −1.152 | −1.016 | +0.167 ± 0.023 | +0.110 | +0.057 ± 0.043 |
| 33 | −0.900 | −0.949 | +0.110 ± 0.025 | +0.107 | +0.003 ± 0.033 |

[Full transfer data and coefficients](data/tri64.json). The residuals share training uncertainty. Although all four peak-band observations exceed four sampling errors in magnitude, the largest residual is about 1.34 combined errors. This is a strong finite-cell control against interpreting this particular spin observable as standalone evidence of a new phase. It cannot exclude an order parameter already encoded at low wavevectors. Existing 120-electron Bragg start warnings still apply. A useful next test would freeze the control before running a new size, then test connected orientational correlations at large separation and compare matched, momentum-projected competing states.
