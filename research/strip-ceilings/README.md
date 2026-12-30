# Proved upper bounds for 2D lattice models from strips joined by gates

Trial states: identical matrix-product strips, joined across every seam by small orthogonal gates. Energies are per site; magnets in S.S units with J = 1,
the Hubbard model with t = 1.

| lattice | bound | status |
|---|---|---|
| kagome | **e_0 <= -0.4352** | proved by `kagome-twelve-spin/run.py` in about 6 minutes on one core (1.16 GB). Earlier: -0.43472 in `kagome-ten-spin/`, -0.43394 in `kagome/` |
| Hubbard 8x8, periodic, U = 8, 28 + 28 electrons | **e_0 <= -0.7131** | proved by `hubbard-8x8/run.py` in about 4.5 minutes on one core (1.2 GB) |
| square | **e_0 <= -0.66848** | proved by `square-long-range/proof/run.py` in about 4.5 minutes on one core (0.95 GB) |
| Shastry-Sutherland, end of the dimer phase | **g_d <= 0.6793** | proved by `shastry-sutherland/proof/run.py` in about 6.5 minutes on one core (1.5 GB) |

The last run of the kagome program gave -0.433971 with an error allowance of 3e-7 (437 s, 0.85 GB).

**Attempts to break the proofs.** For each of them, a second program was written from the text of the entry: ordinary spin or occupation states instead of total spin, its own list of the bonds, its own order of the gates
and electrons. It shares only the numbers (tensors of a small random strip, couplings, gates) and computes every term of the energy by itself. All proof programs passed.

| proof | separate program | energy of random strips agrees to |
|---|---|---|
| kagome | `search/whole.py` | 11 digits (five strips) |
| kagome, ten-spin gates | `kagome-ten-spin/tests/whole.py` | 12 digits (six strips) |
| kagome, twelve-spin gates | `kagome-twelve-spin/tests/whole.py` | 12 digits (four strips) |
| Hubbard 8x8 | `hubbard-search/tests/whole.py` | 14 digits (two strips, all 96 terms of a strip and a seam, explicit electron signs) |
| square | `square-long-range/proof/test_whole.py` | 13 digits (two strips) |
| Shastry-Sutherland | `shastry-sutherland/tests/separate/` | 14 digits (three strips), seams and densities separately to 1e-15 |

They do not test the claimed numbers with the full strips, only the formulas and programs that produce them.

For comparison (24 December 2026, Left to Solve): kagome mark -0.4332, best waiting claim we found -0.433871 (#296279). Square mark -0.668047, best
waiting claims about -0.66682. The first square states (`square/`, about -0.6670) would beat those claims but not the mark, so they were not turned into a proof; `square-long-range/` passes the mark.
Shastry-Sutherland: mark 0.7050, best waiting claim 0.6799099 (#324850).

8x8 Hubbard, same day: best waiting ceilings -0.69103 (#355714) and -0.6878 (#349888), best waiting floor -0.84157 (#348697). Simulations give about -0.767.
The program gave -0.713186 (-0.713182 with OpenBLAS's Haswell kernels), error allowance 7.5e-7.

## Files

* `kagome-twelve-spin/`: the newest kagome submission, its parts, fits and tests (it uses `kg.py` of `kagome-ten-spin/fit/`).
* `kagome-ten-spin/`: the same with ten-spin gates.
* `kagome/`: the first kagome submission. `README.md` there holds the proof.
* `search/`: how its 45 couplings and 64 gate numbers were found. `su2.py` strip engine with full spin symmetry, `net.py` light cones
  of any gate circuit and the fit of the edge couplings, `loop3.py` the self-consistent loop, `cert.py` the proof code, `build.py`
  writes `run.py`, `full.py` growth from nothing, `indep.py` compares the proof code with the older Sz-only code (`u1.py`, `dens.py`).
  `whole.py` computes all 48 bonds of a period of a random strip with separate code (own lattice, gates and spin states) and agrees with `run.py` to 11 digits for five strips, with the fitted gates and with random ones.
  `kagome_couplings.pkl` holds the fitted numbers. These are working scripts with paths of the machine they ran on.
* `hubbard-8x8/`: the Left to Solve submission. `README.md` there holds the proof.
* `hubbard-search/`: `part1.py` to `part5.py` are the parts of `run.py`, joined by `build.py` with the stored numbers. `offline/` holds the PyTorch programs that
  found the gates and couplings (`offline/v2/` is the last loop). `tests/` holds the checks named in the entry's README. `sched.py` times a search plan.
  `row8.py` is an experiment with strips of eight rows.
* `square/`: the first square-lattice search (Sz-conserving), with its couplings `M8.pkl`.
* `square-long-range/`: square lattice with a commuting long-range layer between the strips; the submission and how it was found.
* `shastry-sutherland/`: the submission for the end of the dimer phase, with eight-spin gates in two layers and strips in the exact field of their seams, and how it was found.

## Kagome with ten-spin gates (30 December 2026)

One layer of ten-spin gates, each on two neighbouring bow ties of a seam, with the strip in the exact field of its seams. The bonds between neighbouring gates are products of 1024 x 1024 matrices, so the proof needs seconds for the seams.

| what | energy per site |
|---|---|
| strip of the older entry with 160 multiplets, single bow-tie gates | -0.43350 |
| same strip, ten-spin gates on the hexagon between C(2X) and C(2X+1) / between C(2X+1) and C(2X+2) | -0.43421 / -0.43420 |
| plus a first layer of four-spin gates between the blocks | 0.000006 lower |
| strip and gates in turn: 160 / 400 / 480 / 560 multiplets | -0.43452 / -0.43472 / -0.434725 / -0.434727 |
| the same with half-integer spin on the closing bond, 160 multiplets | -0.4337 |
| strips of five rows, 160 multiplets, whole / half-integer spin | -0.4326 / -0.4331 |

**Twelve spins:** the gate also acts on C(2X+1,h-1) and C(2X,h+1), which close one more triangle in either strip.

| what | energy per site |
|---|---|
| strip of the ten-spin gates with 160 multiplets, ten / twelve spins | -0.43446 / -0.43491 |
| proof program with 60 / 300 / 360 / 400 multiplets | -0.43420 / -0.435224 / -0.435244 / -0.435247 |
| stored gate of 77 / 99 / 110 kB instead of the exact one | 0.00007 / 0.00002 / 0.00001 higher |

A gate on fourteen spins would need 16 times the time for the densities and does not fit into ten minutes this way.

More multiplets give almost nothing now: what is left sits at the seams or in the width of the strips.

In the loop, take every new field as it is (mixing old fields made the energy rise), and grow the strip anew from a small seed in every step: a strip that is only swept keeps a poor choice of multiplets and stays 0.00003 to 0.00006 higher.

## What mattered

1. Spin symmetry. 480 multiplets stand for about 1800 states, and the proof needs a minute.
2. The 24-site period can close on a bond with whole or half-integer spin. Whole is better by 0.001 at 350 states. Most random starts of an
   Sz-only search show one of these two families and never change.
3. Imaginary-time steps instead of the lowest vector of the local problem. The latter let the energy drift up by 0.0001 to 0.0003.
4. Self-consistent edge couplings. Fifteen or so operators per bond are as good as 213 (within 1e-6).
5. A second gate layer, five spins around each hexagon side of the seam: 0.00003 to 0.0001.

## What did not

Strips of 5 or 6 rows (-0.4324 and -0.4315 at about 1050 states, against -0.4337 for 4 rows, before relaxation), three-spin gates on the triangles next to
the seam (no gain), gates that break spin symmetry on the square lattice (no gain).

## Hubbard 8x8

The strip is four rows high and closed to a ring of eight, with 28 electrons and total spin zero. It is symmetric under the half turn (site k to 31-k), so only
half of it is stored and searched. That makes the search four times faster.

| multiplets on a bond | energy per site |
|---|---|
| 800 | -0.7040 |
| 1600 | -0.7095 |
| 3200 | -0.7132 |

The limit of this form is about -0.7165. The other 0.05 is lost at the two seams. A second layer of gates gained 0.0003, and electron numbers that differ between
the strips gained nothing. One strip of eight rows (the whole torus, with one seam instead of two) reached -0.7149 with 1894 multiplets, but a proof needs joint
densities of both edges, which is too slow for ten minutes.
