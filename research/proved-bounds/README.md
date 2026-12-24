# Proved energy bounds without sampling

Rigorous lower bounds on ground-state energies, and matching upper bounds where a small calculation can
give them. No Monte Carlo enters any proof. Everything runs on a CPU.

| folder | systems | what is proved |
| --- | --- | --- |
| `quantum-dot/` | two electrons in a 2D harmonic trap, seven traps | both sides, 14 digits |
| `atoms-sto3g/` | eight atoms in the STO-3G basis | both sides, 2e-12 Ha apart |
| `holstein/` | one electron on Holstein rings | both sides, gap from 6e-11 to 8e-6 of the hopping |
| `chains/` | J1-J2 chains with 24 to 38 or more sites | lower side, 0.03% to 0.18% below the best energies |
| `magnets/` | kagome, shuriken, Shastry-Sutherland, square J1-J2 | lower side for every periodic cell that holds the cluster |
| `squares/` | square J1-J2 magnets of 64 to 196 sites | lower side for each cell and coupling, 0.6% to 4% below the best energies |

`RESULTS.md` lists every number, `bounds.csv` the lower bounds alone, `holstein/runs.txt` the Holstein commands. Each folder's README gives the proof. `replay.sh` checks everything again.

## Rounding

Three standards are used, and each result says which:

- **exact**: integers and fractions only, or intervals with outward rounding (`quantum-dot`, `atoms-sto3g`, `magnets/proof.py`).
- **double with allowance** (`holstein`; `chains` and `squares`, see their READMEs): each final check is a short sum of positive terms, evaluated in
  double precision, with 1e-12 of the sum of all magnitudes subtracted. That is over 100 times the error
  such a sum can make. The iteration that found the trial function needs no accuracy at all.

## Two facts used throughout

**Positive trial function.** If every off-diagonal element of H is zero or negative and f(x) > 0 for every
configuration x, then E0 >= min over x of (H f)(x) / f(x). It holds because
<psi|H|psi> = sum |psi|^2 (Hf/f) + (a sum of squares). f need not be normalizable. (Barta 1937;
Collatz and Wielandt for matrices.)

**Leaving configurations out.** Split the configurations into kept ones S and the rest O, with H = [[A, B], [B', C]].
If C >= v > T as an operator, with v diagonal, then E0 >= min(T, lowest eigenvalue of A - B (v - T)^-1 B').
