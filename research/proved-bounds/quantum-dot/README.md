# Two electrons in a 2D harmonic trap

The centre of mass separates and costs w. The relative motion obeys -f'' - f'/r + (w^2 r^2 / 4 + 1/r) f = (w + e) f,
so E0 = 2w + e at the ground state. With f = exp(-w r^2 / 4) P(r), P is a power series with an exact recursion.

- If f > 0 for every r > 0, the positive-function theorem gives E0 >= 2w + e.
- If f < 0 somewhere, f cut at its first node is a trial state whose energy is below 2w + e after a small change.

The program sums the series in integer interval arithmetic with a bound on the dropped terms. It proves f > 0 on (0, R]
by Taylor steps. Beyond R the potential exceeds the energy and f' > 0, so f keeps rising. At w = 1/6 the answer is
exactly 2/3 (Taut 1993, who solved such special traps in closed form).

`python3 two_electrons.py 0.1 14`, a few seconds to a few minutes each.
