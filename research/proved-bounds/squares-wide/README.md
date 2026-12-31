# Floors for square cells with more operators

Same method, same statements and same kind of proof as `../squares` (read that README first: moments of matchings, Gram blocks,
ground-state blocks, stationarity, what a leftover costs). This folder uses more four-spin operators, and fewer of the kinds that
gained little. All floors are per site for H = sum S.S on edges (J1 = 1) + J2 sum S.S on diagonals.

`floors.csv` lists what each certificate proves, `cells.csv` the best floor of every square cell from this folder and the older ones together.

| J2, 8 x 8 | `../squares` | here | best energy | gap before | gap now |
|---|---:|---:|---:|---:|---:|
| 0.4 | -0.53266304 | -0.53095525 | -0.525653 | 1.33% | 1.01% |
| 0.5 | -0.50884047 | -0.50636741 | -0.4989635 | 1.98% | 1.48% |
| 0.55 | -0.50123513 | -0.49901844 | -0.488820 | 2.54% | 2.09% |
| 0.7 | -0.53427563 | -0.53386144 | -0.522091 | 2.33% | 2.25% |

From J2 = 0.8 on the older set is the better one on 8 x 8.

| J2, 10 x 10 | `../squares` | here | best energy | gap before | gap now |
|---|---:|---:|---:|---:|---:|
| 0.4 | -0.53223553 | -0.53066439 | -0.524361 | 1.50% | 1.20% |
| 0.45 | -0.51900776 | -0.51712747 | -0.510010 | 1.76% | 1.40% |
| 0.5 | -0.50820160 | -0.50590461 | -0.497694 | 2.11% | 1.65% |
| 0.55 | -0.50043598 | -0.49846736 | -0.486930 | 2.77% | 2.37% |
| 0.6 | -0.49871562 | -0.49698546 | -0.478390 | 4.25% | 3.89% |
| 0.7 | -0.53230434 | -0.53206644 | -0.519035 | 2.56% | 2.51% |

At J2 = 0 the 10 x 10 certificate proves -0.67502280. By the mirror argument (below) this is also a floor of the infinite plain lattice and of every larger even
square; the best one there was -0.6757537 (Left to Solve #277352, one certificate for all sizes).

## What is different from `../squares`

1. **Operators** (`wide` in relax.py; numbers are squared distances).
   - spin 1: single spins; S_a x S_b for all pairs; S_a (S_b.S_c) for triples with a nearest pair and no distance above 5;
     (S_a x S_b)(S_c.S_d) in all six ways on every connected group of four sites that has the shape of a square, L, T or Z;
   - spin 0: 1; S_a.S_b for all pairs; S_a.(S_b x S_c) for triangles within one square; (S_a.S_b)(S_c.S_d) on squares;
   - spin 2: pairs;
   - ground-state block <O' [H, O]> - <[H, O'] O>: spin 0 only, all pairs and the triangles.
   - stationarity <[H, A]> = 0 for three spins (up to 9) and five spins (up to 5), as before.
2. **Tables for all couplings at once.** Commutators are kept separately for J1 and J2, so one set-up serves every J2 of a lattice.
3. **Fewer variables for the solver** (`reduce.py`): moments that occur only in fixed combinations are replaced by these combinations
   (8 x 8: 217999 moments, 102273 variables; 10 x 10: 504077 and 224244). Nothing in it has to be trusted: `restore` puts the original
   problem back, and `proof.py` works on the original one.
4. `proof.py` allows four spins per operator when it bounds the size of a commutator.

More steps with `polish` help wherever the first run stopped with a large leftover: 550 steps moved 10 x 10 at J2 = 0 from -0.67608486 to -0.67502280
(`logs/polish10_0.log`). 400 to 600 more steps for 8 x 8 at J2 = 0.4, 0.45, 0.5 and 0.65 and for 10 x 10 at 0.4 and 0.45 gained 1e-4 to 3e-4 each and left a `mismatch` of about 1e-5 in the replay (`logs/polish_more.log`).
At 10 x 10 and J2 = 0.7 the first run ended at -0.53636, below the older -0.53230; 800 more steps brought it just above. The other certificates still have leftovers of up to 3e-4.

The 10 x 10 files for J2 = 1/2 and 3/5 lost one number each when they were first written (it did not fit into 32 bits). It was put back, both
certificates were improved further, and the file format now uses 64 bits. A wrong number in a file can only spoil a floor, never raise it.

## Larger cells

For J2 <= 1/2 the floor of a periodic square also holds on every larger even square and on the infinite lattice (mirror argument, `../open-squares/REPORT.md`,
method 1), and the lowest energy of a cell is concave in J2, so straight lines between floors are floors. `table.py` combines these rules
with the certificates of `../squares`, `../square-range` and `../open-squares`, and computes the open squares again with the better interiors.

## Replay

    python3 replay.py              # every certificate, compared with floors.csv: 1 minute per 8 x 8 file, 3 to 4 per 10 x 10 file on one core, up to 2.5 GB
    python3 replay.py square8_1-2  # one of them, 1 minute
    python3 check_exact.py square 1/2 ; python3 check_exact.py square 3/5
    python3 table.py               # cells.csv, one second

numpy, scipy and g++ are needed. Search again: `python3 certify.py square 8 1/2 12/25` (10 to 30 minutes per coupling on 8 x 8, 15 to 60 on 10 x 10).

## Checks

- `check_exact.py`: energy, stationarity, every block and the size of every moment against the exact ground state of 16 sites; the short problem of `reduce.py` gives the same matrices.
- A separate agent attacked the first 8 x 8 certificates at J2 = 0, 1/2, 3/5 and 13/20 with its own Pauli algebra and explicit states on the real cell
  (`../square-range/breaker/REPORT.md`, part 2). Verdict: sound; its values agree to 2e-13.
  Its program, run afterwards on the 10 x 10 certificates at J2 = 1/2 and 0, gives -0.505904560 and -0.675021311 before the allowance for rounding errors;
  the proofs here give -0.505904604 and -0.675021429 with it (`logs/referee_10x10_*.log`, five minutes each).
  The same program on three of the certificates improved later gives -0.506367385706 (8 x 8, J2 = 1/2), -0.530664348138 and -0.517127432714 (10 x 10, J2 = 2/5 and 9/20) before the allowance;
  the proofs here give the same numbers to 1e-12 before it, and -0.506367404, -0.530664385 and -0.517127466 with it (`logs/referee_*.log`).
- A replay solves a least-squares problem again, so the ninth digit may differ on another machine. The listed floors are therefore cut to eight digits after subtracting 1e-9.
- Double precision with every rounding error bounded, not exact arithmetic.

One 8 x 8 certificate (J2 = 3/5) is not in this folder: that cell is part of a running trial of the project.
