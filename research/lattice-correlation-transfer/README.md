# Frozen transfer on Hubbard and frustrated magnets

**Two local candidates on 15 QMBL problems.** Both are 100-site periodic spin chains. One passed in the original screen. A follow-up using closer source couplings added the second. Neither is supported by Arena. No submission or official record from this experiment.

[Research log](../../log/2026-12-30-X-lattice-correlation-transfer-Codex.md) · [Main screen](comparison.csv) · [Larger sources](comparison-big.csv) · [Closer sources](comparison-small.csv) · [Listed values](targets.csv) · [Earlier four-family test](../frozen-four/README.md)

| System | Listed per site | Closest-source result | Improvement per site |
|---|---:|---:|---:|
| J1–J2 ring, 0.4 | −0.380388200 | −0.380389217669 | 0.000001017669 |
| J1–J2 ring, 0.6 | −0.380804138 | −0.380809861086 | 0.000005723086 |
| Open Hubbard chain, U=8 | −0.563099640 | −0.563099637430 | −0.000000002570 |

**What worked.** Two frozen states close to the target were enough to clear both spin references. Ordinary interpolation cleared the same two. The extra correlation weighting lowered their energies by only 3.62e-10 and 2.53e-11 per site, respectively. The primary screen's larger gain from the weighting was on the Hubbard chain. At U=8, weighting lowered the plain result by 1.47e-6 per site, still 1.20e-6 above the listed value. Reducing the donor separation by four closed most of the remaining gap.

**What failed.** No Hubbard case or periodic square cleared its reference. The two Hubbard rectangles had absolute donor overlaps below 0.002 and one state was better at both endpoints, triggering the plain fallback. The square overlap was only 0.038. A diagnostic that discounts mixing at low overlap improved all nine two-dimensional benchmark energies relative to the primary rule. It added no pass. The fixed bond budget and changes in the source state both limit this comparison.

## How the trial was run

* The [reservation](https://github.com/jjoshua2/open-problems/commit/06c7af352fee8d575427d1f66045434a3cfa3a69) and [solver](https://github.com/jjoshua2/open-problems/commit/209249a9ca56243f684022cee775e98117db17d8) precede the complete [main table](https://github.com/jjoshua2/open-problems/commit/ff4b61d250ffaf16981d00b8bf4b11b324589db6). Earlier results and reference energies were visible. We inspected partial predictions as they completed. This tests transfer with held-out target couplings and no target training. It is not a fully blind leaderboard evaluation.
* [Source construction](donors.py) solves spin-singlet MPS at two off-grid parameters per bracket, then freezes them. The earlier run archived energies only. The upper source starts from a copy of the lower source. Hubbard uses 10+10 electrons on 24 sites and 14+14 on 4×8. PO wraps the short axis, P wraps both. Hopping is −1. Magnets use antiferromagnetic spin-½ exchange with J1=1 and periodic edges. The square includes both diagonals. The ring includes 100 bonds of each range.
* Initial sources are U=7.5 and 8.5, ring J2 ratios at target ±0.0125 and one square pair at 0.385 and 0.615. The singlet multiplet budgets are 160 for the Hubbard chain, 112 for rings and 128 for rectangles and square. [Predictions](predictions.csv) cover 15 listed and eight off-board cases. The earlier comparison used different sources and budgets. The nearest and plain columns isolate mixing and weighting using the same donors.
* [Larger sources](predictions-big.csv) use 256 multiplets with a second seed on all six chains. The [follow-up plan](https://github.com/jjoshua2/open-problems/commit/e45ef3e457f59683ea294e08e887539322699fcb) fixed a narrower bracket before the [additional results](https://github.com/jjoshua2/open-problems/commit/0c806fcf0f054545457eeb39de1cd1372f8e24c7). With the same 256 multiplets and seed, the offsets become ±0.125 for Hubbard and ±0.003125 for the rings. The first and larger wide-bracket tests clear only 0.6. At 0.4 the 256-multiplet wide test still missed by 2.72e-7. The narrower interval matters more than the extra multiplets here.
* The [Arena data](https://qmbl.org/api/open-problems.json) built December 30 UTC gives energies per site. The raw [0.4](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/f98923b811e2e8b76bb8ffd1bcebd13217828984/data/J1J2/chain_100_P_0.4.json) and [0.6](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/f98923b811e2e8b76bb8ffd1bcebd13217828984/data/J1J2/chain_100_P_0.6.json) Pauli totals divide by 400 to give spin energies per site. The gate requires a gain above both 1e-7 and twice any reported SE. Both ring references are DMRG with no listed SE. These are numerical variational expectations with no Monte Carlo SE or rigorous rounding certificate.

## Source-dependent interpolation

Write the Hamiltonian as H(u)=A+uB. Here B measures double occupancy or next-nearest spin correlations. For two normalized donors at a and b, let eL and eR be their own energies per site. Let dL and dR be their own expectations of B per site. The penalties for using the opposite state at a and b are

```text
gL = eR − eL − (b−a)dR
gR = (b−a)dL − (eR−eL)
x  = (u−a)/(b−a)
w  = x gR / ((1−x) gL + x gR)
```

This weight minimizes a quadratic model of the two endpoint costs. It is a transfer heuristic. With a nonpositive penalty the predeclared fallback is w=x. [Transfer code](transfer.py) aligns the signs using the donor overlap, combines amplitudes (1−w,w), and evaluates the normalized Rayleigh quotient. No target matrix element enters the weight. No target diagonalization, sweeps, or fitting. The nearest control breaks ties toward the lower coupling. The [exploratory overlap rule](score.py) returns a dominant donor if it wins both endpoints, otherwise interpolates w with its nearer endpoint in proportion to squared overlap.

## Replay the two candidates without fitting

Run from this directory with NumPy. The compact states are **separate 112-multiplet source replays** of the closer brackets. Truncation keeps whole spin multiplets based on source singular values alone. The archived coefficients are float32, promoted to float64 before contraction. The following commands read the archived tensors with no DMRG library or reference file.

```sh
python spin_check.py ring4n112-D80.npz .4 .495095578860161
python spin_check.py ring6n112-D32.npz .6 .5010992311704805
```

| Compact state | Energy per site | Gain per site |
|---|---:|---:|
| [0.4, D80](ring4n112-D80.npz) | −0.380388912896 | 7.129e-7 |
| [0.6, D32](ring6n112-D32.npz) | −0.380809171258 | 5.033e-6 |

[Independent contraction](spin_check.py) expands reduced singlet tensors with spin-½ Clebsch–Gordan factors. It measures both distances by propagating spin-z products around the ring, including all three wrap bonds. Rotational symmetry gives three times the z correlation for a scalar spin product, including the cross terms. The two contraction routes share the same source states. [Raw evidence](raw/) includes donor norms, hashes, mixed matrix elements, one independent off-grid Hamiltonian check per pair, and direct tensor checks. Large tensors are regenerated by script. Only the compact versions are stored in Git.

Use `python score.py` to regenerate the tables from saved source matrices. Use `python audit.py` to check them and replay the compact states. A complete regeneration with `bash replay.sh` in a separate copy replaces raw outputs and needs Python 3.12.16, NumPy 2.5.3 and block2 0.5.4. Archive hashes are specific to the build. The script uses single-thread CPU solvers and scratch space for larger replays.

[Separate update of previously measured gas results](official-refresh.md).
