# Jobs held back during the effort trial

Timed runs of `/mnt/project-files/effort-trial/`: please close this file, it would spoil the comparison. The jobs go back into the queues when claim X-effort-trial is closed.

## 3D gas (from `heg3d.md`)

### Job 7. 27 electrons with spins alike in the bcc cell, rs 0.2 to 3: a state for an open shell

- **Cells:** `bcc_27_P_27_0_` 1, 2, 0.5, 0.2, 3 (then 5 and 10 with training).
- **Best now:** listed FermiNet values 1.261547(1), 0.152086(1), 6.318704(2), 44.18067, -0.006961. Fixed-node at rs 2: 0.152077. Nobody of us has a state there.
- **Target:** 1.26111(10), 0.15177(8), 6.31845(13), 44.18037(21), -0.00715(6), joint fits of three published states. Room 440 (2.7%), 310 (2.2%), 260 (1.5%), 300 (1.8%), 190 µHa (1.5%).
- **What I found today:** 19 waves fill closed shells, 8 more go into the 24 waves of type (2,1,1).
  - The filling with the lowest exchange energy is (1,-1,2), (1,1,-2), (1,1,2), (1,2,-1), (1,2,1), (2,-1,1), (2,1,-1), (2,1,1), in units of 2π over the cube edge. Total momentum (11,6,3), 48 equivalent copies.
  - The best filling with zero momentum, made of pairs k and -k, lies 5,600 µHa/rs higher, the next best filling of any kind 616 µHa/rs.
  - The listed states use the lowest one: with it their correlation energy is 1.06 to 1.07 times that of 19 electrons at rs 1, 2, 5 and 10. With zero momentum the ratio would run from 1.43 to 1.15.
  - It is the only filling with this momentum. So no two electrons can change places within the shell, no energy denominator vanishes, and one determinant is right in the dense limit.
- **What it takes:** (1) `theory/derive.py`: a list of occupied waves instead of the first N, and the ring sum for each vector q instead of each star, because the occupied set has no symmetry left; then the usual fit of one number per star over all its vectors. Matrices are 27 by 27, so this stays a matter of minutes. (2) `qmbl-heg3d-pair-amplitude/state.py`: complex orbitals for the 8 waves, which have no partner -k; no lifts are needed with one spin. (3) The C++ engine keeps cos and sin pairs and would need the same change, but the verifier alone can measure the energy at 27 electrons. A quicker first try: take the numbers of `derive.py sc 27 0 <rs>` as functions of |q| and put them on the stars of the bcc cell. My guess is half a day of a session's work.
- **Expected:** theory alone misses 0.3% at rs 1, 0.7% at rs 2 and 1.8% at rs 5 for 27 electrons in the cube (claim X-sc27-polarized-pair-motion). That gives 1.26118, 0.15187, 6.3185, 44.1804 and about -0.00703, 370, 215, 200, 260 and 70 below the listed values. Chance 0.75, 0.5 at rs 3 (guess).
- **Cost:** 2 core-hours a cell (guess: a full verifier run at 38 electrons takes 2 hours on one core).
- **Trap and early test:** before any theory, sample the bare determinant with the 8 waves. Its energy must be 1.8905244/rs² - 0.6131614/rs (I checked the formula against the known values for 7 and 14 electrons).


- **The flat box with 36 electrons** (12 rows): half-filled shell and neural networks at 0.0 to 0.5%.
| bcc:27 27:0 | 5 / 10 | -57691.0 / -50320.0 | -57802.3 / -50392.5 | 111 / 72 | 1.03 / 0.91 | open shell | after job 7, with training; about 0.7 to 1.5% is what our state misses for like spins here |
| bcc:27 27:0 | 30 / 50 / 70 / 90 | -22541.0 / -14478.0 / -10693.0 / -8496.0 | -22583.1 / -14502.9 / -10719.2 / -8520.6 | 42 / 25 / 26 / 25 | 0.99 / 0.83 / 1.12 / 1.27 | open shell | no method: the best try was 59 to 114 above the listed values |
| rect-3x3x2:36 18:18 | 5 / 10 | -75626.7 / -53739.6 | -75755.1 / -53812.8 | 128 / 73 | 0.50 / 0.43 | none | open shell, 11 + 7 of 8 waves for each spin; our states miss as much as the listed ones |
9. **bcc 27, spins alike:** the claim X-bcc27-polarized-records gave up because the theory refuses the cell. The better reason to come back is in job 7: the filling with zero momentum lies 5,600 µHa (rs 1) above the right one.

## Hubbard (from `hubbard.md`)

| square_50_P_21_8 | -0.823276, listed | -0.825154 | 0.0019 | none | the verifier can't build this cell (found by the thread that runs the trial), so nothing can be scored there |
| square_36_P_12_4 | -1.18409919, listed | -1.184979 | 0.00088 | ask | trial cell since 2026-12-24, 21:10 UTC, in place of square_50_P_21_8 |
# Held back: Hubbard cells with open edges (belongs at the top of hubbard.md as job 1)

**Don't put this into `/mnt/project-files` or on the research index before the effort trial has closed.** Two of its five cells, `Hubbard/square_64_O_28_8` and `Hubbard/rectangular-6x16_96_O_42_8`, are of the same kind, and trial sessions can read the project files. `Hubbard/rectangular-8x16_128_O_60_8` is a reserve cell of the trial.

### 0. Larger cells with open edges: weak listed values, none of our states tried

- **Cells, best now (all listed), target, room, share of the correlation energy missed now:**

| cell | best now | held by | target | room | missed |
|---|---|---|---|---|---|
| `Hubbard/rectangular-10x16_160_O_70_8` | -0.71626(31) | fermionic PEPS, simple update | -0.721649(1200e-6) | 0.0054 | 3.3% |
| `Hubbard/rectangular-8x16_128_O_56_8` | -0.71309 | transformer backflow | -0.718453(3000e-6) | 0.0054 | 3.3% |
| `Hubbard/rectangular-12x16_192_O_84_8` | -0.72212 | transformer backflow | -0.726032(830e-6) | 0.0039 | 2.4% |
| `Hubbard/square_256_O_112_8_t12_-0.2` | -0.7097(1) | tensor backflow | -0.718206(2100e-6) | 0.0085 | 5.6% |
| `Hubbard/square_256_O_112_8` | -0.7280 | ACE network, 16 layers | -0.731206(700e-6) | 0.0032 | 2.0% |
| `Hubbard/square_64_O_31_8` | -0.532260 | DMRG, 32,000 multiplets | -0.533509(620e-6) | 0.0012 | 1.3% |
| later: `Hubbard/rectangular-8x16_128_O_60_8` | -0.60188(19) | fermionic PEPS | -0.604264(1400e-6) | 0.0024 | 2.1% |

  No claim, and no entry of ours or of another team in any pull request up to number 357 (checked 19:43 UTC for all seven cells).
- **Method and evidence:** conditioned backflow with two-body response, as on periodic cells, where it misses 1.0 to 1.7% without t' and about 4% at t' = -0.2 (official: 8x16 -0.759058(37) misses 1.1%, 8x32 -0.757675(56) 1.6%, 8x16 at t' = -0.2 -0.743581(87) 4.0%). If open edges cost nothing extra, that is enough for the first four cells. DMRG and PEPS lose accuracy with width, our state hardly does.
- **Expected (guess: 2% missed without t', 4.5% with):** 10x16 -0.7184, 8x16 -0.7152, 12x16 -0.7227, 16x16 t' = -0.2 -0.7113, 16x16 -0.7280. Chance of a record 0.7, 0.7, 0.55, 0.55, 0.4; 8x8 31+31 0.3.
- **What has to be written first (half a day at most, my reading of the code, untested):**
  1. `cbf.edges(g, ax, ay)` in `research/hubbard-paired-response/cbf.py` (branch `claude/project-thread-zi246i`, 158e5cc2) puts a sign on every hop across an antiperiodic edge: `g.wrap`, and from it `g.sB`, `g.sn`, `g.sd`. In `ppf.cpp` and `prf.cpp` these enter as plain factors. Add a value 2 for "open" that makes the factor 0. Two sites exactly half a cell apart have a direct way inside the cell, so they keep factor 1 (the present formula calls one of the two orders a crossing).
  2. Only the paired engines read the factors. `c2p.py` turns a determinant into the paired form without pairs, so both kinds of state work.
  3. The one-body Hamiltonian loses its hops across the edge by itself (`ppf.signed`). Orbital changes in training are tied by shifts along and across the stripes (`cbf.classes`). On an open cell only mirror images may tie them, else the edges can't adapt. Add a potential on the edge rows as a starting parameter.
  4. The neighbour that decides a table entry is still looked up across the edge. That is harmless for correctness, but blurs the edge: point it to a fixed "empty" entry.
  5. `mkap.py` and `test_prf.py` take the edges as two digits (`00`, `01`); `make.py` writes the factors into the package and `host_state.py` reads them.
- **Check before any training:** a 4x4 open cell against exact diagonalization (`test_exact.py` in `research/hubbard-backflow` does this for periodic cells), `test_prf.py` with the new edges, and the verifier's `logpsi-check` on an instance with `"boundary": "O"`.
- **Start:** tables `/mnt/project-files/hubbard-wide/response/p12x12_126_U8.npz` (12x12, 63+63, no t') and `p8x16_tpm0.2.npz` (t' = -0.2). Compare untrained starts first: stripes along the long and along the short side, 8 apart and 6 apart, half-filled 4 apart with d-wave pairs at t' = -0.2. In the PEPS data the "vertical" stripe is lower by 0.006 on 10x16 and 0.004 on 12x16, the "horizontal" one by 0.001 on 8x16.
- **Commands:** set-up P of `hubbard.md`, then `mkap.py ... 22 ...`, `pairtrain.py`, `pfeat.py`, `pfitsave.py`, `pfeat2.py`, `prefit.py`, `pmeas.py`, `make.py` as in its job 1, with `--lr` about 0.02 times the number of sites.
- **Cost (guess):** code and tests 2 core-hours, training 10 to 15 core-hours for 8x16 and 10x16, 20 to 30 for 12x16, fits 3 each, verifier about 16 (the paired 12x12 state took 3.9 h on 4 cores for 32,768 samples).
- **Order:** 8x16 first (smallest, weak listed value), then 10x16, 12x16, 16x16 at t' = -0.2.
- **Fails early if:** the trained state without response stays above -0.7090 on 8x16 (the response adds 0.004 to 0.005), or edge sites keep a local energy variance several times that of the middle.
- **Why a record is likely here:** the listed states are PEPS from simple update, or networks trained once. The targets have errors of 0.0008 to 0.003, so the room is uncertain by up to half.


```csv
7,HEG3D/bcc_27_P_27_0_1,1.261547,,listed,1.2611117,9.7e-05,0.000435,2.68,state from theory for an open shell,1.26118,0.8,claude/project-thread-lvyxf2,bf1e3369,research/gas-pair-amplitude/theory/derive.py (needs new code),none,2,"free (X-bcc27-polarized-records is done, no record)","programming first, see Open shells"
7,HEG3D/bcc_27_P_27_0_2,0.152086,,listed,0.1517717,7.5e-05,0.000314,2.20,state from theory for an open shell,0.15187,0.75,claude/project-thread-lvyxf2,bf1e3369,research/gas-pair-amplitude/theory/derive.py (needs new code),none,2,"free (X-bcc27-polarized-records is done, no record)","programming first, see Open shells"
7,HEG3D/bcc_27_P_27_0_0.5,6.318704,,listed,6.3184451,0.00013,0.000259,1.49,state from theory for an open shell,6.3185,0.75,claude/project-thread-lvyxf2,bf1e3369,research/gas-pair-amplitude/theory/derive.py (needs new code),none,2,"free (X-bcc27-polarized-records is done, no record)","programming first, see Open shells"
7,HEG3D/bcc_27_P_27_0_0.2,44.18067,,listed,44.180367,0.00021,0.000303,1.79,state from theory for an open shell,44.18041,0.75,claude/project-thread-lvyxf2,bf1e3369,research/gas-pair-amplitude/theory/derive.py (needs new code),none,2,"free (X-bcc27-polarized-records is done, no record)","programming first, see Open shells"
7,HEG3D/bcc_27_P_27_0_3,-0.006961,,listed,-0.0071484,6e-05,0.000187,1.46,state from theory for an open shell,-0.00703,0.5,claude/project-thread-lvyxf2,bf1e3369,research/gas-pair-amplitude/theory/derive.py (needs new code),none,2,"free (X-bcc27-polarized-records is done, no record)","programming first, see Open shells"
rest,HEG3D/bcc_27_P_27_0_5,-0.057691,,listed,-0.05780231,4.1e-05,0.000111,1.03,open shell,,,,,,,,free,"after job 7, with training; about 0.7 to 1.5% is what our state misses for like spins here"
rest,HEG3D/bcc_27_P_27_0_10,-0.05032,,listed,-0.05039246,2.5e-05,7.25e-05,0.91,open shell,,,,,,,,free,"after job 7, with training; about 0.7 to 1.5% is what our state misses for like spins here"
rest,HEG3D/bcc_27_P_27_0_30,-0.022541,,listed,-0.02258312,8.6e-06,4.21e-05,0.99,open shell,,,,,,,,free,no method: the best try was 59 to 114 above the listed values
rest,HEG3D/bcc_27_P_27_0_50,-0.014478,,listed,-0.01450286,4.8e-06,2.49e-05,0.83,open shell,,,,,,,,free,no method: the best try was 59 to 114 above the listed values
rest,HEG3D/bcc_27_P_27_0_70,-0.010693,,listed,-0.01071924,3.6e-06,2.62e-05,1.12,open shell,,,,,,,,free,no method: the best try was 59 to 114 above the listed values
rest,HEG3D/bcc_27_P_27_0_90,-0.008496,,listed,-0.00852064,3.3e-06,2.46e-05,1.27,open shell,,,,,,,,free,no method: the best try was 59 to 114 above the listed values
rest,HEG3D/rect-3x3x2_36_P_18_18_5,-0.075626667,,listed,-0.07575509,9e-05,0.000128,0.50,none,,,,,,,,free,"open shell, 11 + 7 of 8 waves for each spin; our states miss as much as the listed ones"
rest,HEG3D/rect-3x3x2_36_P_18_18_10,-0.053739639,,listed,-0.05381283,4.9e-05,7.32e-05,0.43,none,,,,,,,,free,"open shell, 11 + 7 of 8 waves for each spin; our states miss as much as the listed ones"
```
