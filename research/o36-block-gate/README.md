# O-36: a size-consistent replacement for the global asinh gate (synthetic test)

Research only. No HEG energy was computed. Library lookup first
(`python3 library/lib.py find asinh gate` -> `bounded-log-gates`;
`--to Hubbard` checked): F-117 already killed the per-electron gate
(cost 50.46/58.73/8.15 µHa/e at 74/114/54), and V-002/V-091 record
that the global gate does not factorize across subsystems.

## The tradeoff is a theorem, not a tuning problem

For a gate `G(v)` on the whole-cell raw correction `v`, exact
additivity over independent subsystems, `G(x+y) = G(x) + G(y)` for all
`x, y`, with `G` continuous, forces `G(v) = c v`. So any nonlinear
global gate is size-inconsistent, and any size-consistent gate must
act on pieces. Numerically, `s asinh(v/s)` at `x = y = s` violates
additivity by -0.319 s.

## Proposed gate: translation-averaged spatial blocks

Assume the raw correction decomposes per electron, `v = sum_i f_i`
(true of the three-body field and most amplitude terms; `f_i` may
still depend on all positions). Tile the cell with blocks of fixed
physical size (fixed mean electrons per block `n0`, so the number of
blocks `M` grows with `N`). For grid origin `o`, let `v_b(o)` be the
sum of `f_i` over electrons in block `b`. Then

    G_block = E_o[ sum_b s_b asinh(v_b(o) / s_b) ],   s_b = alpha sqrt(n0) sigma_f

Averaging over `o` makes it exactly translation invariant; summing
over electrons/blocks makes it permutation symmetric. `exp(G_block)`
is positive, so nodes are unchanged. Two subsystems separated by more
than a block diagonal never share a block, for any origin, so the
gate is exactly additive over them and the gate-induced distant-pair
coupling `d2G/df_i df_j` is exactly zero (the raw `f_i` dependence
can still couple them). Small-signal expansion:
`G = v - E_o sum_b v_b^3/(6 s_b^2) + ...`, slope 1 at origin.

## Synthetic results (`block_gate.py`, seed 20261223, 4000 configs)

`f_i` iid normal, `alpha = 0.5`, `n0 = 13`, global scale matched at
`N_ref = 74`. Full numbers in `results.json`.

| N | global fixed s: Var ratio / slope | global s~sqrt(N) | per-electron | block |
|---|---|---|---|---|
| 26 | 0.565 / 0.743 | 0.386 / 0.608 | 0.386 / 0.609 | 0.376 / 0.610 |
| 104 | 0.335 / 0.565 | 0.388 / 0.610 | 0.389 / 0.611 | 0.378 / 0.614 |
| 416 | 0.170 / 0.395 | 0.397 / 0.618 | 0.394 / 0.615 | 0.379 / 0.615 |

The fixed-scale global gate progressively switches the correction off
as `N` grows; the block gate's signal preservation is `N`-independent,
like the per-electron gate, without its weak tail protection:

Localized clump (13 electrons at `f = F`, rest 0; raw = 13F):

| F | global | block | per-electron |
|---|---|---|---|
| 1 | 7.85 | 4.82 | 9.38 |
| 3 | 12.48 | 6.79 | 16.20 |
| 10 | 17.64 | 8.96 | 23.98 |

Uniform clump at N=208, F=1 (raw 208): global 19.66, block 77.12,
per-electron 150.14. The block response is extensive, as additivity
requires; the global gate's subextensive bound is exactly its size
inconsistency. What the block gate keeps is log protection against a
*localized* tail, which is the compression/clumping failure mode.

Global distant coupling at rms `v`: per pair -0.074 (N=26) to
-0.0097 (N=416), but summed over all distant partners it grows to
about -4.0; block separated-pair coupling is 0 by construction.

Sensitivity at N=208: Var ratio/slope depend only on `alpha`
(0.188/0.433 at 0.25; 0.379/0.614 at 0.5; 0.624/0.789 at 1;
0.834/0.913 at 2), not on `n0` in 6..26; `n0` instead sets the
coupling range and localized-clump response (at alpha=0.5, F=3:
4.14/6.79/10.49 for n0=6/13/26).

## What this does not show

No energy. F-117 shows gate locality can cost tens of µHa/e, so the
next step is a paired energy comparison on a real state (74/30 or
54/90) at matched slope, scanning `n0` and `alpha`, with the origin
average done by quadrature over a few offsets and gradients through
the block sums. Cusp slopes get multiplied by the local gate
derivative, as with the global gate; that must be checked, not
assumed. Cost is `K` origins x `M` blocks per evaluation; `K=8-16`
offset quadrature is the obvious starting point.

Repeat: `OPENBLAS_NUM_THREADS=1 python3 block_gate.py` (~20 s).
