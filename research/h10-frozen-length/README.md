# Can four short-chain states cover the longer hydrogen chains?

**Eight additional research candidates, zero official records.** On H30 and H50 at 3.2 and 3.6 bohr, direct products of a single H10 state at 3.45 bohr beat the listed Hartree–Fock (HF) energies by **1.780–2.628 mHa per atom** in both cc-pVQZ and cc-pV5Z. That is four geometries evaluated in two related bases. No target had an orbital optimization, many-body fit or search over donors.

[Every signed gap](summary.csv) · [Primary results](comparison.csv) · [New length test](holdout.csv) · [Research log](../../log/2026-12-30-X-h10-frozen-length-Codex.md) · [Earlier four-family test](../frozen-four/README.md)

## What the counts mean

| Rule applied unchanged across the grid | Listed HF values beaten out of 40 | New coverage since the earlier trial |
|---|---:|---:|
| Full rotation, primary prediction | 6 | 0 |
| No rotation, predeclared control | 14 | 8 |
| Fractional rotation, developed after the above comparisons | 20 | 8 |

The same eight rows occur in the last two lines. The [earlier trial](../frozen-four/comparison.csv) cleared 12 of the 40, nine of them new then. Across the two studies, 20 unique rows clear the threshold. Of these, three had earlier unscored H30 QZ states. That leaves **17 apparently new to this index**. There is no claim to priority outside this project. Other types of estimates can lie below these variational energies.

The [QMBL data](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/df58aa5389c9e530eb998e64b02c34243039e3dc/data) and the [Arena feed](https://qmbl.org/api/open-problems.json) built December 29, 2026 agree on all 40 target values. The feed flags all 40 as unsupported. All listed methods are HF and have no reported sigma. The gate requires a decrease above both 1e-7 Ha/atom and twice any listed SE. These are deterministic floating-point calculations without a sampling SE. No verifier pair, rigorous bound certificate or submission.

## Why less rotation helped

At short separations, connecting the occupied orbitals across tile boundaries lowers the energy substantially. At large separations, full alignment to the noninteracting occupied band hurts. For example, at H50 QZ and R=3.6, direct transfer beats HF by 1.878 mHa/atom. Full alignment misses it by 8.449. Keeping the CI vector fixed isolates the effect of the orbital rotation on this particular state.

The source determinant probability drops from 0.9104 to 0.3564 across the four spacings. We used that probability as the fraction of every rotation angle. This single rule lowered energy relative to full alignment on **44/44** cases including H40 and H60, and relative to direct transfer on 34/44. Direct transfer remained better on every 3.2 and 3.6 bohr leaderboard case. The result suggests testing the amount of orbital mixing against a source measure of correlation. It does not establish a universal law.

**Fractional rotation gains over HF, mHa/atom**. Positive means lower energy. Every spacing from 1.0 to 1.8 missed in both bases at both lengths.

| R (bohr) | H30 QZ | H30 5Z | H50 QZ | H50 5Z |
|---:|---:|---:|---:|---:|
| 2.0 | 1.636 | 1.763 | 0.011 | 0.142 |
| 2.4 | 4.964 | 5.032 | 3.737 | 3.806 |
| 2.8 | 5.665 | 5.616 | 4.620 | 4.570 |
| 3.2 | 2.612 | 2.531 | 1.979 | 1.900 |
| 3.6 | 1.648 | 1.551 | 1.180 | 1.084 |

The four off-board H40 and H60 comparisons at 2.25 and 3.3 beat their matched single determinants by 13.0–32.0 mHa/atom. The matched determinant is a sine-band reference within the transported space and need not match the optimized HF listed for other cells.

## What was held out

* [Reservation](https://github.com/jjoshua2/open-problems/commit/3853c85dfeb880b3d60b4da60ecd1548be2ec503) and [four source vectors plus 44 predictions](https://github.com/jjoshua2/open-problems/commit/4e1f189bd76e66d4620cf5cc055376880191c077). Only H10 at 1.55, 2.15, 2.65 and 3.45 bohr in a reduced cc-pVTZ basis was solved. Lengths, spacings and bases changed together. Earlier H30/H50 scores were known. This tests transfer without target training with partial blinding.
* [Fractional rule](https://github.com/jjoshua2/open-problems/commit/7322c08b633d10e5367bbd2815cd85dd99a79d9b). Exploratory on the original 44. All targets use the same formula and original vectors.
* [Separate sign predictions](https://github.com/jjoshua2/open-problems/commit/e8d17246a032dc6005e240e5ce5667306225e11f) for ten previously unused length and spacing combinations. [Results and exceptions](../../log/2026-12-30-X-h10-angle-holdout-Codex.md). The fractional rule beat full alignment on all ten. As predicted, it beat direct transfer at 1.75, 2.05 and 2.55 bohr and lost at 3.25 and 3.75 for both H20 and H70. There are no leaderboard claims for these cells.
* The research tables keep the lowest available deterministic estimate per covered row. This retrospective catalog uses eight direct and eight fractional energies here plus two earlier pair and two earlier DMRG estimates at R=2. The DMRG inputs are reproducible by script only. The catalog minimum is never used to score a transfer rule. The three H30 QZ rows with older unscored MPS files remain excluded from the fresh count.

## Construction and checks

[Source and transfer](transfer.py) uses the two lowest isolated H radial s eigenfunctions in cc-pVTZ. In their 20-dimensional H10 span we solve restricted HF and keep the five occupied orbitals and the five independent combinations of atomic 1s orthogonal to them. Spin-singlet full CI is confined to those ten orbitals. The initial top-five projected virtual SVD lost a parity channel at 1.55 and failed the rank test before any targets. An explicit null space fixed the construction for all four sources. [Controls](controls.jsonl) include spins, direct integral comparisons, saved-state checksums and same-source replays.

The donor is nearest in spacing, lower on ties. Atomic overlap projects the two radial functions into each target s basis. Other angular momenta have zero coefficients. Repeat the donor columns and orthonormalize symmetrically in the target metric. A direct product in these orthonormal modes is a fermionic state with fixed charge per tile. Project the atomic 1s frame into this space, take its polar factor and fill the lower half of the open-chain sine band. Polar factors in the occupied and complementary spaces give the closest full alignment U. The [fractional variant](weight.py) uses U raised to the squared amplitude of the source HF configuration.

The main expectation contracts the total one-body density, its Coulomb and exchange terms, plus each tile's connected two-particle density. The [second calculation](check.py) instead transforms the integrals directly into rotated orbitals, puts half the inter-tile field on each endpoint, and applies the summed local Hamiltonian to the CI vector. [All 44 aligned energies](replay.jsonl) agree within 1.3e-14 Ha/atom. Independent enumeration of the complete contracted radial AO integrals, without the translation shortcut, agrees within 7.4e-15 on [all 20 fractional passes](weighted-replay.jsonl), [eight new direct passes](direct.jsonl) and [one aligned check](full.jsonl). Both routes use PySCF and share orbital construction. These checks cannot rule out a shared convention or model error.

## Replay

Run in this directory in a copy of the research branch. Python 3.12.16, NumPy 2.5.3, SciPy 1.18.1, PySCF 2.15.1. All calculations use float64 or complex128 intermediates. Set OMP_NUM_THREADS, MKL_NUM_THREADS and OPENBLAS_NUM_THREADS to 1.

```sh
python score.py
python audit.py
# Optional argument to audit.py is a saved QMBL open-problems.json.
# Recompute from the four archived vectors, without training.
python transfer.py list | xargs -n3 python transfer.py > predictions.jsonl
python transfer.py list | xargs -n3 python check.py > replay.jsonl
python transfer.py list | xargs -n3 python weight.py > weighted.jsonl
python check.py 30 2.4 ccpvqz --full > full.jsonl
bash direct.sh > direct.jsonl
bash weighted_check.sh > weighted-replay.jsonl
for i in $(seq 0 9); do python holdout.py "$i"; done > holdout.jsonl
python score.py
python audit.py
```

Optional source rebuild in a separate copy replaces the archived vectors and their checksums. Run `for r in 1.55 2.15 2.65 3.45; do python transfer.py source "$r"; done > controls.jsonl` first. Check energies when comparing builds because numerical orbital phases can change.
