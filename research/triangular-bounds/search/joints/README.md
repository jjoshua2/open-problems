# Joining the strips with two layers of gates

These scripts found the gates and the couplings of the upper limit in `infinite-lattice/run.py` (version of 25 December 2026). They are not part of the proof. They need PyTorch.

Rows at a seam: r, b, B are the three upper rows of one strip, T, t, s the three lower rows of the next one.

1. `strip_state.py`: the strip state for given couplings, and its two edges in a compressed form (`edges.py`).
2. `fit_gates.py`: fits f (on B, T of two columns) and G (on b, B, T, t of two columns) for a fixed strip state. `layout.py` has the energy.
3. `adapt_strip.py`: the derivative of the joint energy with respect to the strip state, written as couplings of one to three spins on the outer rows, and the
   energy along the line towards them. `strip_couplings.py` is the strip solver with couplings at any distance.
4. `densities.py` and `fit_exact.py`: the last fit of the gates, on the exact densities of the full-size strips.
5. `make_run.py`: writes the numbers into `run.py`, with `coder.py` (arithmetic code) and `reflections.py` (G as 256 reflections).

Steps 1 to 3 use the strip solver `../strip.py`. The one in `run.py` gives the same results to 14 digits in half the time (16 s instead of 33 s for a sweep at bond dimension 400): it merges all
couplings with the same distance into one term, carries the symmetric and the antisymmetric environments in one matrix, and stacks the products into few large ones.

## Fitting the program into 200 kB

| What | Before | Now | Cost in the limit |
|---|---:|---:|---:|
| G: 65536 numbers, now reflections in the basis of the seam's density matrices | 74 kB | 31 kB | 0.000015 |
| Operators X and start for L of the lower limit: 1.5 and 10 times coarser steps | 183 kB | 96 kB | 0.00002 |
| Coder: adaptive arithmetic code in place of lzma | | 2 to 9% less | none |

## Layouts compared

Energy per site, 6 rows, bond dimension 32, all with the same strip state:

| Joint | Energy | Exact evaluation at bond dimension 400 |
|---|---:|---|
| No gates | -0.50100 | |
| Three layers of 4-spin gates (before) | -0.54108 | yes |
| Staircase of 6-spin gates on B, T of three columns | -0.54201 | no |
| Staircase of 6-spin gates on b, B, T, t of one column and B, T of the next | -0.54251 | no |
| Staircase of 8-spin gates on b, B, T, t of two columns | -0.54395 | no |
| **f, then G (now)** | **-0.54300** | yes: ten spins per strip |

A staircase applies its gates one after the other along the strip, so each spin is reached by gates from arbitrarily far away. Its energy converges quickly with the number of
edge states that are kept, but we found no useful bound on the rest: the part that one side of the cut loses decays slowly (0.0003 to 0.001 with 120 states), and only the product
of both sides is small. The bare norm of one step is 3 to 8, so a crude estimate grows with the length.

## What to know before reusing this

- Plain gradient steps on G stall, because most of its 32640 directions act on states that hardly occur. Written as G <- U exp(K) U^T G in the eigenbasis of the density
  matrix at the output of G, with K_ij scaled by 1/sqrt(p_i + p_j + 0.001), L-BFGS converges in 50 to 100 evaluations.
- With 12 edge states per side the fit exploits the compression and runs to a false -0.5486. Use at least 20, and check the result with 48.
- The gates have to be fitted at full size. With strips of bond dimension 400, gates fitted at 64 give -0.54655, gates fitted at 128 give -0.54674, and gates fitted at 400 give
  -0.54680 (all with the same strips). At this size even 36 edge states are too few. `fit_exact.py` compresses only one cut, needs 72 numbers there, and converges in 20 to 40 evaluations of 1.2 s.
- In the derivative with respect to the strip state, remove the part (left fixed point) x (anything) from the coefficient of the empty column. It does not change the state, but with a
  compressed edge it does not cancel exactly, and it is multiplied by the whole energy. Without this step the fitted couplings were nonsense (20 to 30 instead of 1).
- The best edge couplings depend on the bond dimension. Two rounds of `adapt_strip.py` at bond dimension 64 lower the energy there from -0.54219 to -0.54233, but at 400 they raise it from
  -0.54688 to -0.54680. Half a round changes nothing at 400. `run.py` uses the couplings after half a round.
- More sweeps count as much as better couplings: 6 more sweeps at bond dimension 64 lower the energy by 0.00006.

## What else we looked at

- Strips that repeat every two columns, like the gates. The part of the derivative that alternates between even and odd columns has norm 0.029 at each edge, against 0.4 for the uniform part. That is
  worth about 0.0001 per site and doubles the work of the search, so we left it out.
- A layer exp(-i sum theta_ij X_i Y_j) between the two strips, which works well on the square lattice. Linear spin-wave theory gives a loss of 0.0054 per seam and column with this layer and two
  layers of 4-spin gates, 0.0120 with the three layers used before, and 0.0057 with two full layers of 8-spin gates. So large gates do about as much here, and the evaluation stays exact at bond dimension 400.
