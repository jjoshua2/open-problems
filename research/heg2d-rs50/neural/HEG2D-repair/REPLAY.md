# Reproducing the calculations

Run from this folder with the adjacent research packages intact. Use Python 3.12, NumPy, SciPy, Numba, Matplotlib, a C++ compiler and JAX x64 on CPU. The short analysis needs neither network access nor new chains. The SHA-256 manifest covers the inputs, scripts and outputs. The smaller prediction manifest records the two density hypotheses selected before inspecting the four new cases. It is an internal research record.

~~~bash
bash replay.sh
~~~

The archived tables can also be read with NumPy and SciPy alone via report.py, stability.py, calibrate.py and neural_split.py after sourcing env.sh. By default reports compare the computed numbers against the archived JSON. Use --write in a disposable copy to generate new results.

## Independent checks

~~~bash
source env.sh
bash ../HEG2D-hierarchy/compile.sh
python check26.py
python check_motion.py
python check_law.py
python -c "from check_units import check; check('37_P_37_0_10'); check('42_P_21_21_10')"
python stress26.py
python diagnose.py
python plot.py
~~~

The analytic kinetic routine uses the gradient and Laplacian of the full trial. If the added log term is $f(W)$ then the gradient is $f'(W)\nabla W$ and the Laplacian is $f'(W)\Delta W+f''(W)|\nabla W|^2$. For threshold $B$ and $t=\max(W-B,0)$, the cap has slope $(1+t^2/B^2)^{-3/2}$ and second derivative $-3t(1+t^2/B^2)^{-5/2}/B^2$. The saved local-energy polynomials separate the linear and quadratic derivative terms. In report.py, composing another scalar function transforms $E_0+M+K$ to $E_0+f'M+((f')^2+f'')K$. All quantities there use µHa per electron.

On the capped neural state the analytic kinetic energy and independent Cartesian Hessian calculation agreed within $2.0\times10^{-10}$ µHa/e on four ordinary points and $1.6\times10^{-8}$ on eight forced compressions including active saturation. Both implementations used the same Ewald potential for this comparison. On the zero-term control the maximum difference was below $5\times10^{-7}$. The local energies on four probes each at 37/10 and 42/10 agreed with the independent unit check within $3\times10^{-9}$. The output-space log amplitudes and gradients for the composed neural trials and plain transfer rules agreed with the forward calculations within $10^{-10}$ on the tested configurations.

## Regenerate the samples

These commands overwrite research artifacts. Run them only in a copy. Per-run floating-point differences may change stochastic trajectories. Generated raw draws are temporary. Each plain checkpoint came from the [patunz archive](https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e/checkpoints). The new instance files use the previous square Γ convention with updated identifiers and densities. The neural weights are [bf2_frozen.npz](../bf2_frozen.npz). See the [previous study](../HEG2D-hierarchy) for the common field, transport estimator and compression test, and the [license](../../LICENSE).

~~~bash
source env.sh
bash holdout.sh
python sample26.py
python energy26.py
python extrapolate.py --generate --write
python direct.py --blocked --generate --write
python direct.py --generate --write
python report.py --write
python stability.py --write
python neural_split.py --write
python calibrate.py --write
python stress_law.py --write
python stress26.py --write
python diagnose.py --write
python plot.py
~~~

The direct.py runs use 24 chains of 400 blocks each. Every block proposes 16 steps of the same reversible mixture targeting the capped baseline. Each step proposes an unlike-spin exchange with probability 0.2 and otherwise a Gaussian displacement of width 0.008 box lengths. If $T$ is the eight-step motion map, accept the block using the change in $w=2A+\log|\det\partial T|$. Detailed balance of the baseline kernel cancels the squared baseline amplitude in this ratio. In the second run, before every 25th block starting at zero, also propose a fresh uniform box and use the change in $2\log|\Psi_{cap}|+w$. The proposal density is constant in both directions. Discard 200 blocks and retain every other subsequent block. Both runs measure the same integration-by-parts energy integrand as the response calculation, without importance weights. They provide independent sampling evidence and share the analytic energy implementation.

## Files

- cap.npz and zero.npz contain the two baseline energy expansions, probes, charge and spin mode diagnostics, acceptance rates, seeds and checkpoint digest.
- archive/ holds four new plain SJB runs. The earlier eight archives stay in HEG2D-hierarchy. Each contains a quadratic energy expansion at fixed coordinates, including the importance log weight.
- cap_motion.npz and zero_motion.npz contain only the four features needed for the 26/50 extrapolation, at both half and full duration. The raw positions can be regenerated using sample26.py.
- blocked.npz preserves the failed direct sampler. direct.npz contains the second run. Their energies are in µHa per electron.
- state_reciprocal.py provides the plain checkpoint adapter via build, with the secondary spin rule in build_spin. state26.py exposes build, build_spectral, build_reciprocal and the exploratory build_total. Load with env.sh and enable JAX x64. The research adapters depend on sibling modules and have no official verifier score.
