# Square J1-J2 magnets: two exact Lanczos steps on projected pair states

Prepared by an AI system (Claude), not checked by a person. Energies are per site in S.S units, one standard error in brackets.

## The state

    psi(x) = det f(up sites, down sites)
    Psi(x) = psi(x) (1 - t u + s (W - w + u^2)),    u = E_L - m,   E_L = (H psi)/psi,   W = (H^2 psi)/psi - E_L^2

`f` depends only on the displacement (up to boundary signs), with f(r) = f(-r): a spin singlet. It starts from d-wave pairs with a d_xy part, the gapless spin liquid of [Hu and others](https://arxiv.org/abs/1304.2630), and every value f(r) is then trained freely. The factor is a quadratic polynomial in H acting on psi, that is two Lanczos steps, with all pairs of bonds summed exactly as matrix traces (method and code from `research/weak-magnets` on branch `claude/project-thread-tnoj1t`).

Only two numbers, t and s, matter in the factor (m shifts them, w is a constant), and `two.py` finds them from a 3 x 3 eigenvalue problem.

## Results

Direct sampling with our own code, the samples that chose t and s:

| J2 | 12x12 | 14x14 | 16x16 | 18x18 |
|---|---|---|---|---|
| 0.4 | | -0.52318(9) (-0.52287) | | -0.52290(6) (-0.52259) |
| 0.45 | -0.50956(5) (-0.50932) | -0.50930(3) (-0.50899) | -0.50923(3) (-0.50886) | -0.50906(3) (-0.50874) |
| 0.5 | | -0.49668(5) (-0.49674) | | -0.49659(6) (-0.49651) |
| 0.52 | -0.49235(8) (-0.49120) | | -0.49223(5) (-0.48582) | |
| 0.55 | -0.48641(9) (-0.48607) | -0.48605(5) (-0.48581) | -0.48602(9) (-0.48565) | -0.48589(7) (-0.48557) |

The second bracket is the lowest variational value listed on 24 December 2026. 14x14 at 0.5 misses and 18x18 at 0.5 ties. The 10x10 cell at 0.55 ties as well. The official verifier (second sampler) gives -0.492398(12) for 12x12 at 0.52.

## What we tried on the factor

- **Exponential form** (the one that won on Shastry-Sutherland): no better than the polynomial here, at 14x14 and 18x18, and rare configurations in the switching region between the two forms raise the energy. `shape.py` compares five forms on stored tables.
- **Another operator in the factor** (`kernels.py`): replacing H's J2 by 0, 0.3 or 0.8, or adding third neighbours, loses 0.0005 to 0.003 per site at 10x10. H itself is the best choice.
- **14 extra local terms** (`feat.cpp`, `features.py`): the best adds 0.00003 per site, held out.
- **Refitting f underneath the factor** (`refit2.py`, 52 parameters, 10x10): no gain. f from the plain state is already right.
- **Staggered order in f** (`sym=2`, J2 = 0.4, 10x10): lowers the plain state by 0.0005 but, after the two steps, ends 0.0005 above the singlet.
- **Stripe or plaquette freedom** (2 x 2 supercell, J2 = 0.55 and 0.6, 10x10): no gain.

## Files

- `fit.py` trains f. `two.py` samples and solves for t and s. `measure2.py` measures the energy directly. `table.py`, `setnum.py`: a longer sample for t and s.
- `pair.cpp`, `pair.py`, `second.py`, `cells.py`: ratios, E_L, W, lattices. `test_second.py`: check against all configurations of a 4x4 cell.
- `entry/state.py` is the state for the verifier, `entry/fast.cpp` the same function for CPUs, `entry/make_entry.py` writes and compares both. In them k = 1e-9 switches the exponential off.

Licence Apache-2.0.
