# One electron on a Holstein ring

H = -sum (c+_i c_{i+1} + h.c.) + w sum b+_i b_i - g sum n_i (b_i + b+_i). A change of sign of b turns g into -g.
In the occupation basis every off-diagonal element is then zero or negative. Configurations are written as phonon numbers n_j at
distance j from the electron; a hop shifts them all. Trial functions depend only on these numbers, and the bound
covers every momentum. Phonon numbers are not cut off.

## The floor

Take f = A(n_0) prod_{j != 0} B(n_j) with A / B = h(n) = 1 + (w - s) n and 0 <= s <= w. A hop to a neighbour with n phonons changes
f by h(n) / h(n_0) <= 1 / h(n_0) + (w - s) n. Each phonon next to the electron keeps an energy s, and those further
away keep w. So, as an operator inequality,

    H >= f0 + s (n_{-1} + n_1) + w (all phonons further away) + U(n_0),

whenever A > 0 has local energy >= f0 in the one-site problem w n - U(n) - 2 / h(n) with ladder g sqrt(n).
`one_site()` finds A and checks n <= 300 directly. Beyond that it uses A(n+1) / A(n) = c / sqrt(n+1), whose local energy grows with n.
With s = 0, U = 0 this is already a bound for any ring of 3 or more sites.

## Small rings: `ring.py N w g M` (4 and 6 sites)

Keeps all configurations with at most M phonons and eliminates the rest above a simpler floor.

## Weak and medium coupling: `polaron.cpp` (6 or more sites)

Keeps configurations with n_0 <= T0 and s1 (n_{-1} + n_1) + s2 (n_{-2} + n_2) + sf (others) <= Q. The rest is eliminated
at an energy T below the floor there. The positive-function bound is then applied on the kept set. The same set gives
a trial state, hence the upper bound.

`polaron N w g T0 s1 s2 sf Q iterations`

## Strong coupling: `window.cpp` (every ring with N >= 2L + 3)

f = F(phonons within L sites) prod B(n_far). When the electron hops, one far site enters the window with k phonons. The gain is at most
F(new) B(lost) / B(k), and those k phonons cost w k. The two hop directions bring in different sites, because N >= 2L + 3. So the local
energy inside the window, with the worst k taken in each direction, covers every state outside.

At most M phonons are kept in the window. Fuller windows are eliminated above the floor in two steps:

1. A hop that overfills the window by bringing back k phonons is split with 2 |x y| <= a x^2 + y^2 / a, a = w k + b, with b = 1.5
   for k <= 3 and 0 above. The part w k is covered by the phonons themselves. The part b is charged to
   configurations with M - 2 or more phonons, for both directions. The fuller side pays 1 / a.
2. Adding a phonon at the electron leads to exactly one fuller configuration. It costs g^2 (n_0 + 1) / (floor - T).

`window w g L M iterations 0 1 q` gives the lower bound; q scales B and is chosen for the best result, and any q gives a valid bound.
With q = 0 it gives the energy of the best state without phonons outside the window: an upper bound on the same rings.

## The window with costs: `costs.cpp` (every ring with N >= 2L + 3)

The same idea with L up to 11. Each phonon at distance d costs c_d, and a configuration is kept when the total cost is at most Q.
The number n_0 at the electron does not count, so it needs no cut:

- For n_0 > T0 the trial function continues as F(n_0) / F(n_0 - 1) = c / sqrt(n_0), c = 1.5 g / w. Its local energy there is at least
  w n_0 / 3 - g c - (the largest charge below), which is checked once at n_0 = T0 + 1. Because c_1 (T0 + 1) > Q, no hop links these
  configurations to other kept ones.
- A configuration y outside has at most two kept neighbours, one per hop, since removing a phonon at the electron leaves its cost
  unchanged. H on the outside is at least floor(y), so each neighbour x may use half of floor(y) - T. By 2 |x y| <= a x^2 + y^2 / a
  that charges x with a = 2 / (floor(y) - T).
- A hop brings back an unknown number k of phonons from outside the window. For each direction the worst k is taken: either the
  result is kept, and the gain is F(new) B(lost) / (B(k) F) - w k, or it is not, and the charge is a - w k. As k grows past
  the first configuration that is not kept, a - w k only falls.

`costs w g Q T0 iterations q c_1 ... c_L`; q = 0 gives the upper bound from the same set, on rings with N >= 2L + 1.

Build all three with `g++ -O3 -march=native -fopenmp`.
