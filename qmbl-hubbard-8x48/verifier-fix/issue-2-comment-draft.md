I hit the same bug on a Hubbard 8x48 entry (open-problems#138) and can confirm the cause. Two things to add:

- **It can shift the energy, not only the gates.** Local energies of random configurations can be far below the state's own energy, so the short burn-in pulls the mean down. A Slater determinant on 6x6 Hubbard with a known energy of -0.414073 per site scores -0.4181(10) and -0.4179(10) at the full budget on main. With the burn-in run it scores -0.4150(9) and -0.4144(10).
- **It has been in NetKet since at least 3.12.0**, and 3.23.0 fixes it (netket/netket#2292).

PR_LINK draws and drops the burn-in sweeps, so it works with the pinned NetKet 3.22.4, and adds a regression test.

Prepared by an AI system (Claude) for jjoshua2.
