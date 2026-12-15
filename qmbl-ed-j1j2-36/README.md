# Exact ground state of the 6x6 J1-J2 Heisenberg torus at J2 = 0.35 (QMBL)

Exact lowest eigenvalue of `J1J2/square_36_P_0.35` (36 sites, periodic, J1 = 1, J2 = 0.35, S = sigma/2) in the
symmetry sector S^z = 0, momentum (0,0), trivial representation (A1) of C4v, even under global spin inversion.

| quantity | value |
|---|---|
| E / site, spin S.S convention | **-0.5454847764660818** |
| E total, spin S.S convention | -19.637451952778946 |
| E total, Pauli sigma.sigma convention (QMBL stored) | -78.54980781111578 |
| sector dimension | 15,804,956 |
| Lanczos iterations | 55 |
| residual estimate beta_k \|y_k\| | 1.4e-7 |
| next Ritz value in the sector (E/site) | -0.51842 |

Run time 2395 s on 8 CPU cores for the sector build plus Lanczos (log in `logs/sq36_035.log`); a few GB of memory.

## Method

`ed_j1j2.py` builds the basis of orbit representatives under the 288 spatial symmetries of the torus (36
translations x C4v) times global spin inversion (576 operations). All characters are 1, so
<r'|H|r> = sqrt(O_r/O_r') x (sum of the amplitudes of H|r> that land in the orbit of r'). Representatives are
found with a prefix-bucketed Gosper enumeration in numba; the Hamiltonian is applied on the fly; the lowest
eigenvalue comes from plain Lanczos (random start, seed 1234; stops when the energy changes by less than 1e-12
and the residual estimate is below 1e-6). The start vector lies in the sector, so the output is the lowest
eigenvalue within the sector; it is also a strict variational upper bound on the true ground-state energy.

## Command

    pip install numpy numba
    python ed_j1j2.py --L 6 --J2 0.35 --out sq36_035

It writes `sq36_035.json` and `sq36_035_lanczos.npz`. The run is deterministic up to floating-point summation order.

## Validation

* 4x4, J2 = 0.5: `python ed_j1j2.py --L 4 --J2 0.5` gives -0.5286202094621779 E/site, equal to QMBL's exact
  `J1J2/square_16_P_0.5` (-0.5286202094621775, ED).
* 6x6, J2 = 0.4: `python ed_j1j2.py --L 6 --J2 0.4` gives -0.5297450057499699 E/site (`logs/sq36_040.log`),
  equal to 2e-15 to QMBL's exact `J1J2/square_36_P_0.4` (-0.5297450057499722, ED, VarBench). This checks the
  bonds, matrix elements, symmetry reduction and sector on the 6x6 lattice.
* Ground-state sector: for 4x4 at J2 = 0.35 and 0.5, a full S^z = 0 diagonalisation with no spatial symmetry
  (`check_full_ed_4x4.py`, `logs/full_ed_4x4_*.log`) has the same lowest eigenvalue as the symmetry sector
  (-0.566244754 and -0.528620210 per site; sector run for J2 = 0.35 in `logs/sq16_035.json`). On 6x6 the sector
  contains the exact ground state at J2 = 0.4 (above), and QMBL's exact J1J2 = 0.3 value is -0.5624595; J2 = 0.35 lies between.
* Literature: the 6x6 E0 = -0.54548 at J2 = 0.35 is in Table 1.1 of arXiv:0905.4854 (as recorded in QMBL's data
  for this instance), consistent with -0.545485.
