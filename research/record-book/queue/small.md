# Work queue: small systems and everything else

*Timed runs of `/mnt/project-files/effort-trial/`: please close this file, it would spoil the comparison.*

24 December 2026, 19:47 UTC. Covers `TFIsing/*`, `Impurity/*`, `QDot2D/*`, atoms, molecules, Holstein, Hubbard-Holstein, Bose-Hubbard and solids. At the end: the 57 problems with a known answer, and the proved lower bounds. Energies are totals as QMBL prints them (hartree; effective hartree for dots), unless a unit is given.

**Where it stands.** The Ising cells are finished: 20 of 24 have a public entry of ours and the other four can't be beaten. The impurity cells are matched to about 1e-9, but the official verifier can't score them yet. It takes no atoms, molecules, dots, solids or electron-phonon systems at all. So there is no cheap *verified* record left in this group. What is left are small systems that one deterministic calculation settles. Those get a row in the QMBL table without the verifier.

## Do these rows count?

- **In the QMBL table: yes.** RULES.md 8.3 takes a deterministic exact solution, and since 16 December also "the lowest eigenvalue of H in a stated finite subspace". It needs code at a fixed commit, the command and the stated subspace, but no trained state, log or sampling. QMBL reruns the code. 34 rows of ours came in this way (17 Holstein rings, 6 hydrogen chains, 11 lattice values; counted in QMBL's `data/`).
- **As a verified record: no.** They don't pass the official verifier, so they miss the rule in our brief. Jobs 1 to 6 are of this kind.
- **How to send them is open.** The old issue form was closed on 16 December, and the Open Problems checks ask for a state these don't have. Our issue 46 asks QMBL how; no answer by 24 December, 19:25 UTC. So prepare code, command and README at a pinned commit and tell the user. Send jobs 1 to 6 as one package, not one issue per cell.

Scripts are at the end of this file. They need `pip install pyscf basis-set-exchange mpmath` (none of the three Python environments checked on this machine has PySCF) and the instance files: `git clone --depth 1 https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard qmbl`.

## Ranked jobs

### 1. Eight atoms in the STO-3G basis: exact values are ready, only the entry is missing

| cell | listed (Hartree-Fock) | exact | lower by | real correlation energy |
| --- | ---: | ---: | ---: | ---: |
| `Atom/Be_q0_s0_sto3g` | -14.35188 | -14.4036551081 | 0.0518 | 0.0518 |
| `Atom/B_q0_s1_sto3g` | -24.14899 | -24.1892649171 | 0.0403 | 0.0403 |
| `Atom/C_q0_s2_sto3g` | -37.08959 | -37.2187335506 | 0.1291 | 0.0203 |
| `Atom/C_q1_s1_sto3g` | -36.87037 | -36.9116538587 | 0.0413 | 0.0413 |
| `Atom/N_q0_s3_sto3g` | -53.5545 | -53.7190101626 | 0.1645 | 0 |
| `Atom/O_q0_s2_sto3g` | -73.6618 | -73.8041502333 | 0.1424 | 0 |
| `Atom/F_q0_s1_sto3g` | -97.9865 | -97.9865049587 | rounding | 0 |
| `Atom/Ne_q0_s0_sto3g` | -126.6045 | -126.6045249968 | rounding | 0 |

- **Method and evidence:** full CI, proved from both sides to 2e-12. A second program (PySCF) gives the same eight numbers.
- **Chance:** the numbers are certain. That QMBL accepts them: about 0.8 (guess; it did so for six hydrogen chains in the same basis).
- **Start:** branch `claude/project-thread-y4dqlj`, commit `80c8782da7ff0caf3c0d1a9a02b2b9332b2cf8fb`, `cd research/proved-bounds/atoms-sto3g && python3 atoms.py`. Log: `../replay/atoms.log`.
- **Cost:** under 0.01 core-hours (six of the eight took 10 CPU seconds here). No training, no verifier.
- **Trap:** the big gains for C, N and O are not physics. The listed values are Hartree-Fock energies of the low-spin state (PySCF gives -37.08959, -53.55454 and -73.66182 for it), while the cells ask for the high-spin state. Say so in the entry.

### 2. Dots with three electrons: first upper bounds for five cells, a lower one for the sixth

| cell | best upper bound now | other listed value | S = 5 | S = 6 | S = 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| `QDot2D/harmonic_3_O_2_1_w0.28` | 2.2395(1), VMC | 2.2339(1), fixed-node DMC | 2.238446 | 2.236966 | **2.236033** |
| `QDot2D/harmonic_3_O_2_1_w0.25` | none | 2.0440875, CCSD | 2.043759 | 2.042478 | |
| `QDot2D/harmonic_3_O_2_1_w0.444445` | none | 3.254085, CCSD | 3.255780 | 3.253300 | |
| `QDot2D/harmonic_3_O_2_1_w1` | none | 6.36773, CCSD | 6.379138 | 6.374293 | |
| `QDot2D/harmonic_3_O_2_1_w1.77778` | none | 10.400855, CCSD | 10.410819 | 10.404067 | |
| `QDot2D/harmonic_3_O_2_1_w4` | none | 21.146404, CCSD | 21.161347 | 21.152017 | |

- **Method:** full CI over all oscillator states with nx + ny up to S (`dotci.py` below, new today). RULES.md 16.4 names this kind of calculation as `variational`. Coupled-cluster values are not upper bounds, so they are no bar to clear.
- **Evidence:** all numbers in the S columns are from today's test runs. For two electrons, two separately written programs agree to 8 digits and approach the exact value from above.
- **Target and room:** at w = 0.28 the diffusion Monte Carlo value 2.2339(1). Room 0.0056, or 3.3% of the correlation energy (Hartree-Fock 2.4048). S = 7 already takes 0.0035 of it, 35 times the listed error.
- **Expected:** about 2.2345 at S = 11 (my extrapolation in 1/S²). Chance of a lower upper bound: certain at w = 0.28; any value is the first in the other five.
- **Start:** `python3 dotci.py 0.28 2 1 11 0.28 1`, then the other five with S = 11 and the frequency in both places. Commit the script first, so that the entry has a pinned commit.
- **Cost:** S = 7 took 9 CPU seconds. Scaled by operation count: 0.04 core-hours per cell at S = 9, 0.4 at S = 11, 3.5 at S = 13. All six at S = 11: about 2.6.
- **Traps:** all four parities were run at S = 5 in all six traps. The lowest is parity 1 (parity 2 is the same state turned by 90 degrees), with S² = 0.75; it must stay so. A basis frequency other than the trap's may converge faster; not tested.

### 3. Atoms with one valence electron, and one with two: listed neural-network values fall in seconds

| cell | listed (FermiNet) | upper bound today | lower by |
| --- | ---: | ---: | ---: |
| `Atom/Be_q0_s0_none_bfd` | -1.00969 | -1.0099754 | 2.9e-4 |
| `Atom/Na_q0_s1_none_bfd` | -0.1821 | -0.18214394 | 4.4e-5 |
| `Atom/Na_q0_s1_none_stu` | -0.1821 | -0.18212704 | 2.7e-5 |
| `Atom/Na_q0_s1_none_ccecp` | -0.18618 | -0.18620613 | 2.6e-5 |
| `Atom/Li_q0_s1_none_stu` | -0.19602 | -0.19603668 | 1.7e-5 |
| `Atom/Li_q0_s1_none_bfd` | -0.19631 | -0.19632592 | 1.6e-5 |
| `Atom/Li_q0_s1_none_ccecp` | -0.196844(2) | -0.19685284 | 8.8e-6 |

- **Method:** one electron: diagonalization in 28 Gaussians. Two electrons: singles and doubles CI, which is exact within the basis.
- **Evidence:** the instance files say that all three potentials were taken "from PySCF", as here. A denser basis moves Na with the BFD potential by less than 1e-9.
- **Chance:** the numbers are certain. The listed values except Li ccECP have no error bar, and the two Na values of -0.1821 may only be rounded.
- **Start:** `for c in Be_q0_s0_none_bfd Na_q0_s1_none_bfd ...; do python3 valence.py qmbl/data/Atom/$c.json; done`
- **Cost:** about 0.01 core-hours for all. **Value:** seven rows, little physics.
- **Traps:** Be and Mg with the other potentials don't work this way: 80 functions end 1.0e-4 to 3.3e-4 above the listed values. The `ecepp` potentials are not in PySCF.

### 4. Dots with four and six electrons

| cell | best upper bound now | other listed value | tested |
| --- | ---: | ---: | ---: |
| `QDot2D/harmonic_4_O_3_1_w0.28` | 3.7194(1), VMC | 3.7145(1), fixed-node DMC | 3.730867 at S = 4, 3.724765 at S = 5 |
| `QDot2D/harmonic_6_O_3_3_w4` | none | 62.249613, CCSD | 62.297206 at S = 4 |
| `QDot2D/harmonic_6_O_3_3_w100` | none | 1119.79, CCSD | 1119.879164 at S = 4 |

- **Expected:** 3.718 to 3.719 for four electrons at S = 8 or 9, by the convergence seen for three (guess). Chance of beating 3.7194: 0.7 (guess). The six-electron cells have no upper bound, so S = 4 is already the first.
- **Room:** four electrons 0.0049; the percentage is unknown, QMBL lists no Hartree-Fock value.
- **Start:** `python3 dotci.py 0.28 3 1 8 0.28 3`, then S = 9. `python3 dotci.py 4 3 3 6 4 0` and `python3 dotci.py 100 3 3 6 100 0`.
- **Cost (scaled):** four electrons 0.13 core-hours at S = 8, 0.7 at S = 9, 2.9 at S = 10. Six electrons 0.35 each at S = 6, 4.4 at S = 7.
- **Early sign of failure:** four electrons must be below 3.7215 at S = 7 (80 CPU seconds). If not, stop.

### 5. Water in the 6-311G basis: full CI makes it an exact value

- **Cell:** `Molecule/H2O-ge8915f_q0_s0_6311g`. Best now -76.009 (Hartree-Fock).
- **Expected:** -76.1745, from CCSD(T) at -76.17448. Room 0.165, all of the correlation energy. PySCF reproduces the listed value (-76.009393), so basis and geometry fit. Singles and doubles CI gives -76.165484 in one second, already a valid upper bound.
- **Chance:** 0.95 that it converges (guess).
- **Start:** `python3 ci_cell.py qmbl/data/Molecule/H2O-ge8915f_q0_s0_6311g.json fci`
- **Cost:** about 1 core-hour, scaled from a run with 13 orbitals (8.6 seconds). 19 orbitals, 135 million determinants, a quarter of them by symmetry; about 7 GB of memory (estimate).
- **Trap:** full CI only pays here. LiH has as many determinants, but in 155 orbitals PySCF's method would need hundreds of core-hours per step.

### 6. First upper bounds for eleven molecule cells

- **Cells:** aug-cc-pCVQZ for LiH (`Molecule/HLi-R3.015_q0_s0_augccpcvqz`), Li2, N2, CO, NH3, CH4, O3, C2H4; aug-cc-pCV5Z for N2, CO, NH3. Today they list only CCSD(T), which is not an upper bound.
- **Method:** singles and doubles CI. It gets 99% of the correlation energy in LiH (test in cc-pVTZ) and 94% in water. For N2, CO and O3 expect 80 to 90% (guess), so these values stay above CCSD(T). They are firsts, not good energies.
- **Expected:** LiH about -8.068 against CCSD(T) -8.0687 (guess).
- **Start:** `python3 ci_cell.py qmbl/data/Molecule/HLi-R3.015_q0_s0_augccpcvqz.json cisd`. Do LiH first and scale from it.
- **Cost:** not measured. The Hartree-Fock step for LiH did not finish within 19 seconds on one busy core. Guess: 0.2 to 3 core-hours per cell; 0.5 to 30 GB of scratch disk.
- **Traps:** hydrogen has no core functions, so it takes aug-cc-pVQZ/5Z (the script does this). Too large here: 5Z for CH4, O3, C2H4, and QZ for C4H6.

### 7. Impurity cells: finish the check of our open verifier change

- **Cells:** `Impurity/TB-DMFT_9` (-112.90428524413696, entry #82), `TB-DMFT-SOC_9` (-112.87177033766945, #84), `TB-DMFT_19` (-224.3360713063006, #119). They lie 3e-10 to 1.5e-9 below the listed DMRG values and wait for [verifier pull request 3](https://github.com/quantum-many-body-leaderboard/verifier/pull/3).
- **Work:** the sampling check in that change wrongly rejects valid states with complex local energies. `IMPURITY_VERIFICATION.md` on the shared research branch gives a two-state example and five steps. Start: `jjoshua2/verifier`, commit `66161dc2ad5a0bfcdc8c94237329c406cf635304`, `python tests/test_mps.py --netket --tenpy`.
- **Cost:** 2 to 5 core-hours (guess). **Chance** that all three then count: 0.4 (guess; the gain is a billionth, and QMBL decides).
- **Don't** run more DMRG for the other five cells: no room.

### 8. Official runs for the seven 21x21 Ising entries that only have our own sampling

- **Cells:** `TFIsing/square_441_O_h` with h = 2 (#278), 2.5 (#279), 2.8 (#280), 2.9 (#281), 3.1 (#283), 3.2 (#284), 3.5 (#285). h = 3 is done: -3.1824931(7) per site, new record.
- **Gain:** proof, no lower energy. QMBL measures entries itself, so do this only if cores idle. Most useful first: h = 2.9, the largest margin (6.7e-5 per site). h = 2, 2.5 and 3.5 beat the listed values only within their rounding.
- **Start:** branch `claude-q19-ising-20261223`, commit `bdc8b64b5a64314b453fd20cdc79e64882551e55`, folder `research/tfising-dmrg`. I read these commands against the usage texts but did not run them:
  ```
  for f in kern fstate; do g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC $f.cpp -o $f.so; done
  python tofst.py states21/square_441_O_2.9.npz s.fst
  F=qmbl/data/TFIsing/square_441_O_2.9.json
  python op_verify.py score --instance-file $F --state c:fstate.so --params s.fst --seed 1 --out s1.json
  python op_verify.py score --instance-file $F --state c:fstate.so --params s.fst --seed 2 --second --out s2.json
  python op_verify.py combine --instance-file $F s1.json s2.json
  ```
- **Cost:** 3.8 hours per seed on 4 cores, so about 30 core-hours per cell (log `2026-12-24-Q-19-ising-21x21-Claude.md`).
- **Traps:** needs the warm-up fix of our verifier pull request 4, otherwise only 16 of 4,096 warm-up sweeps run. Needs a processor with AVX-512.

**Not a job for a cheap session:** 51 open dots hold 7 or more electrons. Nine of them have no upper bound at all. In 27 others the best listed trial state lies between 0.019 below (neural networks for 12 and 20 electrons) and 0.49 above diffusion Monte Carlo (42 and 56 electrons). Our electron-gas states would probably help at the large end (guess). But nothing sampled counts until QMBL's verifier takes dots. Offering such a verifier needs the user's yes.

## The rest

| cells | best now | target | room | method | remark |
| --- | --- | --- | --- | --- | --- |
| `TFIsing/square_441_O_4` | -4.12694 per site | -4.1269589(242) | none | done | the listed value lies below the true energy, by rounding |
| `TFIsing/square_400_O_3` | -3.18197 per site (DMRG) | -3.1818972(268) | none | done | the listed value looks too low; ours is -3.1819124(6) |
| `TFIsing/square_64_P_3.05` | -207.46509(13) | -207.46534(2), ours | 2 sigma | done | essentially exact; nobody can reach the 3 sigma asked for |
| `TFIsing/square_144_O_2` | -346.98277872 | the same | below 1e-6 | DMRG | ours at bond 1024: -346.9827747 |
| `Impurity`, other five | listed DMRG | the same | 2e-9 relative | none | |
| `QDot2D/harmonic_5_O_3_2_w0.28` | 5.5448(1) | 5.5338(1) | 0.011 | CI | 5.5777 at S = 4; S = 8 costs 2.9 core-hours and may just miss |
| Six-electron dots (3+3), w up to 1 | FCI, VMC, FermiNet | DMC | up to 0.015 | CI | converges too slowly; 3.797 against 3.569 at w = 0.1, S = 3 |
| Holstein, 18 one-electron rings | ours, listed | proved floor | at most 8e-6 | done | |
| Holstein, `chain_4_P_e4_w4_g2` | -10.292 | -10.29198866 | none | done | same number, more digits |
| Holstein, seven chains with 2+2 electrons | printed to 2 or 3 decimals | none | unknown | tensor network | such a state fits neither route |
| `Atom/He_q0_s0_none` | -2.90372(1) | -2.903724377 | 4e-6 | correlated basis | 50 functions gave -2.9037230; inside the listed error |
| `Atom/Li_q0_s1_none`, `Be_q0_s0_none` | -7.47807(3), -14.66736(7) | -7.478060, -14.667356 (from my memory) | none | none | |
| Li, Be, LiH, Li2 in aug-cc-pCV5Z | Hartree-Fock or CCSD(T) | none | unknown | full CI | the basis for Li and Be is in neither PySCF nor Basis Set Exchange |
| `Molecule/H2O-ge8915f_q0_s0_roosaugdzano` | -76.0672 | none | unknown | CI | the standard basis gives Hartree-Fock -76.06384, so the source used another one |
| Other atoms and molecules, solids (11) | neural networks | none | unknown | GPU | not scorable |

## Taken

- Bose-Hubbard (8, lower bounds) and Hubbard-Holstein (43): the user's other agent. Branches `research/hubbard-holstein-ed-20261224` and `research/hubbard-holstein-warm-20261224`; issue 51 is unanswered.
- `QDot2D`, two electrons (7): exact values sent as issue 46.
- `TFIsing` (20): entries #160 to #164, #229 to #234 and #278 to #286.
- `Impurity` (3): entries #82, #84 and #119.
- Proved lower bounds: claim `X-lower-bounds-sum-of-squares` is active.
- Nobody holds atoms, molecules or dots with three or more electrons (claims read 24 December, 19:35 UTC).

## The 57 open problems with a known answer

A value from simulation or extrapolation is no upper bound, so it can't be entered. Only a state or a deterministic calculation can.

| family | cells | cheapest entry that counts | cost |
| --- | ---: | --- | --- |
| `TFIsing` | 24 | 20 entered, 4 can't be beaten | none |
| `Impurity` | 8 | 3 entered and waiting for the verifier (job 7); for the other 5 the listed value is the answer | job 7 |
| `QDot2D` | 7 | sent (issue 46): `two_electron_dots.py` at commit `a40b2d64efba010c6fa12445d2e1dfee9001077c`, folder `research/record-book/dots` | none, wait |
| `Heisenberg` | 8 | a sampled state. Open squares with 900 to 2,704 sites have 2.2e-4 to 3.7e-4 J per site of room; the honeycomb with 98 sites has none. See the magnets queue | not estimated |
| `HEG3D` | 10 | a sampled state, see `heg3d.md`. For 7 electrons at rs 1 to 10, full CI in a stated set of plane waves could also go in by rule 8.3; I didn't check whether it beats the listed values | not estimated |

## Proved lower bounds

- `CERTIFIED_LOWER_BOUNDS.md` on the shared research branch names 572 cells (my count): Hubbard 161, J1-J2 95, Heisenberg 77, 2D gas 73, 3D gas 72, Ising 41, Holstein 18, atoms 8, Bose-Hubbard 8, Shastry-Sutherland 8, dots 7, t-J 4.
- Upper and lower bound meet for 33: seven dots (2e-14), eight atoms (2e-12) and 18 Holstein rings (at most 8e-6). The 2D magnets are 3.7 to 11% apart, the J1-J2 chains less than 0.2%.
- None is submitted. QMBL has not answered the user's request (issue 43). Until then only collect.
- For some 30-site Holstein rings the file has two rows; the later one, marked HOL-C, is tighter.

## Corrections

1. The coverage map says that no record can be claimed for the 693 problems the verifier can't score. Rows can be: 17 of ours (Holstein) are in the QMBL table.
2. `exact.csv` lacks the eight STO-3G atoms (job 1). With them, 65 open problems have a known answer. The 18 Holstein rings are known to 8e-6.
3. QMBL's Hartree-Fock values for C, N and O in STO-3G belong to the low-spin state, not to the state the cells ask for.
4. `exact.csv` gives -0.54596707 as the best value for the honeycomb with 98 sites. An entry by scidis (Open Problems pull request 59) has -0.5460126(9).
5. The task named 7 dots; QMBL has 80 open ones. It has no Rydberg family.

**Not checked:** job 6 beyond LiH in a small basis; the Ising commands of job 8; whether QMBL takes jobs 1 to 6 as a package; the listed sources of the CCSD values.

## Scripts (tested 24 December with PySCF 2.15.1)

`dotci.py`
```python
#!/usr/bin/env python3
"""Upper bounds for electrons in a 2D harmonic trap, H = sum(-grad^2/2 + w^2 r^2/2) + sum 1/r.
Full CI over every determinant built from the oscillator states of frequency b with nx+ny <= S: the lowest
eigenvalue in that finite space lies above the true energy.
usage: dotci.py w up dn S [b=w] [parity=all]     parity 0..3: odd in x adds 1, odd in y adds 2"""
import sys, math, time
import numpy as np
from pyscf import fci

def displace(k, n):                       # <i| exp(ik(a+a^+)) |j> without its phase i^|i-j|
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1):
            a, x, l0, L = i - j, k * k, 0.0, 1.0
            for t in range(1, j + 1): l0, L = L, ((2 * t - 1 + a - x) * L - (t - 1 + a) * l0) / t
            D[i, j] = D[j, i] = math.exp(0.5 * (math.lgamma(j + 1) - math.lgamma(i + 1)) - x / 2) * k ** a * L
    return D

def integrals(w, S, b):
    X, Y = np.array([(i, s - i) for s in range(S + 1) for i in range(s + 1)]).T
    one = np.diag(np.arange(S + 1) + 0.5) * (b * b + w * w) / (2 * b)
    for i in range(S - 1): one[i, i + 2] = one[i + 2, i] = (w * w - b * b) / (4 * b) * math.sqrt((i + 1) * (i + 2))
    h = one[X][:, X] * (Y[:, None] == Y) + one[Y][:, Y] * (X[:, None] == X)
    il = np.tril_indices(len(X)); dx, dy = abs(X[:, None] - X)[il], abs(Y[:, None] - Y)[il]
    t, g = np.polynomial.hermite.hermgauss(4 * S + 8); g, t = g[t > 0], t[t > 0]
    F = 2 * S + 4; L = []                 # 1/r = (1/2 pi) int d^2q exp(iqr)/q, exact quadrature in q and angle
    for ti, gi in zip(t, g):
        for f in range(F):
            c = math.pi / 2 * (f + 0.5) / F
            A, B = displace(ti * math.cos(c), S + 1), displace(ti * math.sin(c), S + 1)
            L.append((A[X][:, X] * B[Y][:, Y])[il] * math.sqrt(gi * math.sqrt(2 * b) / F * math.exp(ti * ti)))
    L = np.array(L) * (-1.0) ** ((dx + dy) // 2); par = dx % 2 + 2 * (dy % 2)
    return h, (L.T @ L) * (par[:, None] == par), X % 2 + 2 * (Y % 2)

if __name__ == "__main__":
    a = sys.argv[1:]; w, up, dn, S = float(a[0]), int(a[1]), int(a[2]), int(a[3])
    b = float(a[4]) if len(a) > 4 else w; todo = [int(a[5])] if len(a) > 5 else range(4)
    t0 = time.time(); h, eri, sym = integrals(w, S, b); N = len(h); print(f"{N} orbitals, integrals {time.time()-t0:.1f} s", flush=True)
    for irrep in todo:
        s = fci.direct_spin1_symm.FCI(); s.orbsym, s.wfnsym, s.conv_tol, s.max_cycle = sym, irrep, 1e-9, 200
        try: e, c = s.kernel(h, eri, N, (up, dn))
        except Exception as x: print("parity", irrep, "no state:", str(x)[:60]); continue
        s2 = fci.spin_op.spin_square(c, N, (up, dn))[0]
        print(f"w {w} electrons {up}+{dn} S {S} b {b} parity {irrep}: E <= {e:.8f}  S^2 {s2:.3f}  converged {s.converged}  {time.time()-t0:.1f} s", flush=True)
```

`valence.py`
```python
#!/usr/bin/env python3
"""Atoms with one or two valence electrons in a core potential.  One electron: lowest eigenvalue in 28 s-type
Gaussians.  Two: singles and doubles CI, which is full CI for two electrons, in even-tempered s, p, d, f shells.
Both are upper bounds, no sampling.  usage: valence.py <instance json> [n_s,n_p,n_d,n_f]"""
import sys, json
from pyscf import gto, scf, ci
d = json.load(open(sys.argv[1])); p = d["params"]; el = p["element"]
ecp = {"bfd": "bfd", "ccecp": "ccecp", "stu": "stuttgart"}[d["instance_id"].split("_none_")[1]]
nl = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "10,8,5,3").split(",")]
if p["N_up"] + p["N_dn"] == 1: bas = [[0, [0.002 * 1.5**k, 1.0]] for k in range(28)]
else:
    low = {"Be": [0.012, 0.018, 0.04, 0.07, 0.12], "Mg": [0.010, 0.014, 0.03, 0.05, 0.09]}[el]
    bas = [[l, [low[l] * 1.9**k, 1.0]] for l, n in enumerate(nl) for k in range(n)]
m = gto.M(atom=el, spin=p["N_up"] - p["N_dn"], ecp={el: ecp}, basis={el: bas}, verbose=0)
assert m.nelectron == p["N_up"] + p["N_dn"]
h = (scf.UHF if m.nelectron == 1 else scf.RHF)(m).run(conv_tol=1e-12)
e = h.e_tot if m.nelectron == 1 else ci.CISD(h).run(conv_tol=1e-10).e_tot
best = min((r["energy"], r["sigma"] or 0) for r in d["rows"] if r["bound_type"] == "variational")
print(f"{d['instance_id']}  {m.nao} functions  E <= {e:.8f}   listed {best[0]}({best[1]})   lower by {best[0]-e:.2e}")
```

`ci_cell.py`
```python
#!/usr/bin/env python3
"""Hartree-Fock, singles+doubles CI or full CI for one finite-basis QMBL atom or molecule (all electrons).
usage: ci_cell.py <instance json> hf|cisd|fci [basis name to use instead]"""
import sys, json, time
from pyscf import gto, scf, ci, fci, ao2mo, symm, lib
import basis_set_exchange as bse

d = json.load(open(sys.argv[1])); p = d["params"]; name = sys.argv[3] if len(sys.argv) > 3 else p["basis"]
def basis(el):                            # hydrogen has no core, so aug-cc-pCVXZ means aug-cc-pVXZ there
    n = name.lower().replace("pcv", "pv") if el in ("H", "He") else name
    return gto.basis.parse(bse.get_basis(n, elements=[el], fmt="nwchem", header=False))
at = [(a["el"], a["r"]) for a in p["geometry"]] if p.get("geometry") else [(p["element"], (0, 0, 0))]
m = gto.M(atom=at, unit="Bohr", basis={e: basis(e) for e in {a[0] for a in at}}, charge=p["charge"], spin=p["N_up"] - p["N_dn"],
          symmetry=sys.argv[2] == "fci", verbose=0)
t0 = time.time(); h = scf.RHF(m).run(conv_tol=1e-11); mo = h.mo_coeff
print(d["instance_id"], name, m.nao, "orbitals, Hartree-Fock", h.e_tot, "listed", sorted((r["energy"], r["method"]) for r in d["rows"]), f"{time.time()-t0:.1f} s", flush=True)
if sys.argv[2] == "cisd":
    c = ci.CISD(h).run(conv_tol=1e-9); print("singles and doubles CI, upper bound", c.e_tot, "converged", c.converged, f"{time.time()-t0:.1f} s")
if sys.argv[2] == "fci":
    s = fci.FCI(m, mo); s.conv_tol, s.max_cycle, s.verbose, s.wfnsym = 1e-10, 100, 5, 0
    e, c = s.kernel(); print("full CI", e, "converged", s.converged, f"{time.time()-t0:.1f} s")
```
