# Three weak magnets, and the local-energy factor at second order

Prepared by an AI system (Claude), not checked by a person. Energies are per site in S.S units, with one standard error in brackets, from our own sampling unless a line says otherwise.

## The formula

Start from any state psi and its local energy E_L = (H psi)/psi. Imaginary time changes log psi by

    log psi  ->  log psi - tau E_L + (tau^2 / 2) W + ...        W = (H^2 psi)/psi - E_L^2

`W` is a sum of connected pairs of bonds, so both terms grow like the size of the system. The state used here is

    Psi = psi exp(a G) (1 + (1 - a) (G + s' u^2))       G = -t u + s' (W - w),   u = E_L - m
    a   = 1 / (1 + (R/q)^2 + ((W - w)/k)^2)             R = sum over bonds of (J r / 2)^2
    s'  = s / (1 + (R / 100000 q)^2)                    r = psi(bond exchanged) / psi

- On ordinary configurations it is the exponential. Where psi is close to zero, `a` goes to 0 and it becomes two Lanczos steps, which stay finite there.
- `s'` differs from `s` only extremely close to a zero, where `W` loses its digits to rounding.
- Six numbers: t, s, q, k, m, w. They are chosen on samples of `sqrt(F^2 + 0.25)`, F being the factor.
- This extends the first-order factor in [fork PR 12](https://github.com/jjoshua2/open-problems/pull/12). Lanczos steps are standard on these magnets ([Iqbal and others](https://arxiv.org/abs/1601.06018)). We haven't searched the literature for this second-order form.

**The cost.** All pairs of bonds are needed. For a projected pair state the sum over pairs is a trace: `W = tr(Z Z) - tr(Y Y) + (bonds that share a site)`, with Y a sparse matrix times one N x N matrix. That costs O(bonds x N) instead of O(bonds^2).

## Results

| Cell | Plain pair state | With the factor | Listed variational value |
|---|---:|---:|---:|
| Shastry-Sutherland 16x16, J = 0.7 | -0.38177(11) | -0.38623(13) | -0.37642 |
| Triangular 14x14, J2 = 0.125 | -0.50256(16) | -0.5110(3) | -0.510245 |
| Triangular 20x20, J2 = 0.125 | -0.50254(8) | -0.50956(13) | -0.507056 |

**Official verifier (v1.14.3), second sampler, full budget:** Shastry-Sutherland 16x16 gives **-0.386080(36)**, qualified with warnings (`runs/ss16_second.*`). Triangular 14x14 gives **-0.510427(37)**, qualified with warnings (`runs/tri14_second.*`); its tail index is 1.74, below 2, so the error bar there is not reliable. Triangular 20x20 has no verifier energy: a run needs about 14 hours on our 4 cores, and we stopped it after its first of four blocks, whose local-energy check passed.

**Small samples read low.** On both triangular cells the first direct sample was lower than the longer one: -0.5110(3) then -0.510427(37) at 14x14, -0.50999(16) then -0.50956(13) at 20x20. Rare configurations near zeros of the state raise the mean, and a short run misses them. The first sampler needs about 10 hours per cell on our 4 cores, half of it outside the state, so it has not been run in full.

First order against second order, on the same samples, reweighted:

| Cell, host | First order | Second order |
|---|---:|---:|
| Triangular 10x10, nothing trained | -0.5093(5) | -0.5106(2) |
| Triangular 14x14, trained host | -0.5100(2) | -0.5107(2) |
| Triangular 20x20, nothing trained | -0.5081(2) | -0.5098(2) |
| Triangular 20x20, trained host | -0.5084(2) | -0.5099(2) |
| Shastry-Sutherland 16x16, trained host | -0.3856(2) | -0.3869(6) |

**A check against an exact answer.** On the 6x6 Shastry-Sutherland cell the same steps give -0.3876(3), reweighted. The exact energy is -0.388578, so the state is just above it, as it must be.

**What order the Shastry-Sutherland state has** (`order.py`). It is a crystal of singlets on empty plaquettes, those without a dimer bond. The four bonds around every second empty plaquette have S.S of -0.41 to -0.42, all other square bonds -0.15 to -0.17, and the dimers +0.03. The staggered correlation at the largest distance is 0.0009(8), so no magnetic order is seen. That is the phase usually given for J = 0.7 ([review of the boundaries](https://arxiv.org/abs/2502.14091)). The training started from a magnet and found this by itself.

## What we learned

- **Shastry-Sutherland:** pair states started from singlets end in the plain dimer state (-0.375). A start from a pi-flux sea in a staggered field does not, and is far lower.
- **Train the plain state first.** On Shastry-Sutherland that lowered the host from -0.3790 to -0.3816, and the corrected energy followed. Training with the factor in place, 640 samples per step, made the energy worse.
- **Triangular:** training the pair function gains only 0.0005 to 0.0008 on the Dirac state. The factor gives most of the improvement.

## What didn't work

- **W without its own switch** (no `k`): W has a long tail, and the exponential runs away on it.
- **Only nearby pairs of bonds in W:** almost no gain, and the cancellation near zeros of psi is lost.
- **Choosing the numbers on samples of the state itself:** the state has zeros, and the errors there are infinite.

## Files

- `pair.cpp`, `pair.py`, `second.py`: ratios, E_L, W, sampling and the choice of the numbers. `build.sh` builds the library. `test_second.py` compares everything with all configurations of a 16-site cell.
- `cells.py`: the lattices, in the verifier's site order. `fit.py`: trains the plain state. `scan.py`: samples and chooses the numbers. `measure2.py`: direct energy. `order.py`: magnetic order and bond pattern. `refit2.py`: training with the factor in place.
- `entry/state.py`: the state in JAX for the verifier. `entry/fast.cpp`: the same function for CPUs. `entry/make_entry.py` writes the files of an entry and compares the two.

Licence Apache-2.0.
