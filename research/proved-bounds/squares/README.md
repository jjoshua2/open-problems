# Floors from sums of squares

Proved lower bounds on the ground-state energy of periodic spin-1/2 magnets. For any operator O the ground state has <O' O> >= 0, and also <O' (H - E0) O> >= 0. A positive combination of such statements that adds up to H - e proves E0/N >= e. We search that combination with a semidefinite solver, then prove the result separately.

The relaxation follows J. Wang et al., arXiv:2604.01555 (solver values), and the plain-square certificate of mrcoven94, Left to Solve #277352 (spin-adapted operators, matching moments, stationarity of three-spin operators). No code was taken from either. New here: four-spin operators next to long-range pairs, the condition <O' [H, O]> >= 0 in the same certificate, stationarity of five-spin operators, any lattice and any coupling, and a proof with every rounding error bounded.

## What is proved

Let the state be the projector on the ground states, divided by its trace. It commutes with H and has every symmetry of H: translations, point group, spin rotations, time reversal. Write D_ab = sigma_a . sigma_b.

1. **Moments.** The mean of a Pauli string is zero unless each axis appears an even number of times. Then it is the sum, over the ways to pair equal axes, of one number per matching (a set of disjoint pairs). This is the general form of an invariant tensor. For up to three pairs that number is the mean of the string that gives every pair its own axis, so its size is at most 1. For four pairs the matchings are not independent. We take the least-norm solution of <product of D over a matching> = sum of 3^(loops) y. The least nonzero eigenvalue of that 105 by 105 matrix is 30 and |D| <= 3, so |y| <= sqrt(105) 81 / 30 < 28.
2. **Gram blocks.** For operators O_i, translated over the cell, sum over r of e^(ikr) <O_i' T_r O_j> is a positive matrix for every momentum k. We use one component of each multiplet:
   - spin 1: S_a, S_a x S_b, S_a (S_b.S_c), (S_a x S_b)(S_c.S_d);
   - spin 0: 1, S_a.S_b, S_a.(S_b x S_c), (S_a.S_b)(S_c.S_d);
   - spin 2: the symmetric pair, the three-spin tensors, the symmetric pair times S_c.S_d.

   Operators that are odd under time reversal carry a factor i, so all inner products are real. With an inversion centre each block is real in a suitable basis.
3. **Ground-state blocks.** <O_i' [H, O_j]> - <[H, O_i'] O_j> is positive too, because it is <O' (H - E0) O> twice.
4. **Stationarity.** <[H, A]> = 0 for three-spin and five-spin A.
5. **The floor.** Given positive Z and multipliers, the energy equals the sum of tr(Z G), the equalities and a remainder. Each term of the remainder costs at most its coefficient times the largest size of that moment.

`proof.py` does step 5. It shows Z is positive by comparing it with C C' from a Cholesky factor, and it bounds the rounding error of every coefficient by counting operations. The result is double precision with an allowance (about 1e-10 per site), not exact arithmetic.

Operator ranges (largest squared distance between any two sites): all pairs; three spins 5; four spins 2; ground-state blocks 2.

## Files

- `words.cpp`: products of operators as integer combinations of moments.
- `relax.py`: lattices, operator sets, blocks in momentum space.
- `solve.py`: Douglas-Rachford iteration with Anderson acceleration, and the repair step that removes the mismatch.
- `certify.py`: search and prove. `replay.py`: prove the stored certificates again.
- `check_exact.py`: compares everything assumed above with the exact ground state on 16 sites.

`floors.csv` lists the floors, rounded down. Certificates hold the matrices Z before the repair step, rounded to a grid of about 1e-9.
