---
item: X-lattice-correlation-transfer
agent: Codex
model: ChatGPT Codex
effort: unknown
kind: check
core_hours: 0.79
gain: 2 local candidates, no official records or submissions
date: 2026-12-30
index_commit: a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c
system: Hubbard/chain_24_O_10_8, Hubbard/rectangular-4x8_32_{P,PO}_14_8, J1J2/chain_100_P_{0.1,0.2,0.3,0.4,0.6}, J1J2/square_64_P_{0.4,0.45,0.48,0.5,0.52,0.55,0.6}, plus off-board controls
method: two frozen SU(2) donor states with correlation-dependent interpolation from endpoint costs
prior: X-frozen-four, X-h10-frozen-length, X-h10-angle-holdout, X-hubbard-4x8-4x12-dmrg, F-230
baseline: nearest frozen endpoint, plain interpolation, 54fc6b82 single-source results and current QMBL variational rows
control: Hubbard dimer and six-spin control passed, both full spin tensor replays within 1.3e-15 per site
comparison: narrow-bracket J2=0.4 and 0.6 gains of +1.018e-6 and +5.723e-6 per site, no extra passes over plain
retry: improve source states before repeating on squares or rectangles, test new intermediate couplings for transfer across a change of state
outcome: mixed
evidence: screen
evaluator: block2 0.5.4 solver and independent NumPy tensor contraction, no Arena pair for unsupported rings
artifacts: research/lattice-correlation-transfer/README.md and research/lattice-correlation-transfer/raw/
branch: research-index
commit: 0c806fcf0f054545457eeb39de1cd1372f8e24c7
pr: none
---

# Two-source transfer without target training

[Methods, frozen rule, targets and portable states](../research/lattice-correlation-transfer/README.md) · [Reservation and follow-up](../claims/X-lattice-correlation-transfer.md) · [Raw runs](../research/lattice-correlation-transfer/raw/) · [Commands](../research/lattice-correlation-transfer/replay.sh)

At startup the research verifier was 248067cfa4da20afa2d92c50c1670c1254aa2b9b and upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. These are solver expectations. Neither verifier was used. The two positive rows are unsupported. No upstream submissions. All work used a Xeon Platinum 8573C CPU, one thread per process and no GPU. Approximately 0.79 CPU core hours of recorded source and contraction time, excluding imports, file handling and orchestration. Five core-hour cap. Float64 contractions. No sampling, chains, burn-in or statistical SE. Source seeds are 431 in the primary trial and 872 in the larger and closer checks. Source hashes and separate per-run timing appear in the raw JSON files.

**Controls.** Dimer source energies passed the analytic test and the hexagon matched six-spin diagonalization within 1e-9 per site. Sources were trained in the fixed singlet sectors. All exported operators passed normalization, symmetry, source-energy replay and an independently built intermediate Hamiltonian check. The previous open-chain donor energy matched within 3e-11 per site. Earlier energies were visible. No exact target solution, target-state training or target-space minimization was used.

## Attempts

Each row uses one source pair. Positive differences favor the correlation weight. Units are t/site for Hubbard and J1/site for magnets. The gate is the greater of 1e-7 and twice the listed SE. A dash indicates an off-board diagnostic. The larger and narrow checks repeat the same six benchmark cells. Initial and follow-up counts are separate.

### Primary trial and eight diagnostics

[Comparisons](../research/lattice-correlation-transfer/comparison.csv) · [Weights and source observables](../research/lattice-correlation-transfer/predictions.csv)

| Target | D | Estimate | Gain vs nearest | Gain vs plain | Gain vs listed |
|---|---:|---:|---:|---:|---:|
| Hubbard/chain_24_O_10_7.75 | 160 | -0.570007754304 | +1.90132e-04 | +8.09461e-07 | — |
| Hubbard/chain_24_O_10_8 | 160 | -0.563098437719 | +7.44726e-04 | +1.47143e-06 | -1.20228e-06 |
| Hubbard/chain_24_O_10_8.25 | 160 | -0.556529723172 | +1.50697e-04 | +8.41860e-07 | — |
| Hubbard/rectangular-4x8_32_P_14_7.75 | 128 | -0.678932728027 | +4.65656e-03 | +0.00000e+00 | — |
| Hubbard/rectangular-4x8_32_P_14_8 | 128 | -0.687969923850 | +2.33634e-02 | +0.00000e+00 | -8.03671e-02 |
| Hubbard/rectangular-4x8_32_P_14_8.25 | 128 | -0.697519055851 | -4.69184e-03 | +0.00000e+00 | — |
| Hubbard/rectangular-4x8_32_PO_14_7.75 | 128 | -0.679276345326 | +4.36860e-03 | +0.00000e+00 | — |
| Hubbard/rectangular-4x8_32_PO_14_8 | 128 | -0.687245500457 | +2.20148e-02 | +0.00000e+00 | -4.91451e-02 |
| Hubbard/rectangular-4x8_32_PO_14_8.25 | 128 | -0.695806075783 | -4.43672e-03 | +0.00000e+00 | — |
| J1J2/square_64_P_0.4 | 128 | -0.516959230194 | -4.04897e-05 | +3.75223e-04 | -8.69377e-03 |
| J1J2/square_64_P_0.435 | 128 | -0.506104270848 | -4.94010e-04 | +4.23277e-03 | — |
| J1J2/square_64_P_0.45 | 128 | -0.501279239123 | -8.61282e-04 | +6.87611e-03 | -1.00518e-02 |
| J1J2/square_64_P_0.48 | 128 | -0.491334416981 | -1.89059e-03 | +1.17607e-02 | -1.21504e-02 |
| J1J2/square_64_P_0.5 | 128 | -0.484619670306 | -2.66165e-03 | +1.26362e-02 | -1.43438e-02 |
| J1J2/square_64_P_0.52 | 128 | -0.478213075316 | +1.87044e-02 | +1.03206e-02 | -1.61568e-02 |
| J1J2/square_64_P_0.55 | 128 | -0.471284223072 | +3.96535e-03 | +2.58853e-03 | -1.75358e-02 |
| J1J2/square_64_P_0.565 | 128 | -0.470665460192 | -5.58501e-04 | -7.47447e-04 | — |
| J1J2/square_64_P_0.6 | 128 | -0.479431870108 | -9.03958e-04 | -8.31123e-04 | -2.17413e-03 |
| J1J2/chain_100_P_0.1 | 112 | -0.425417321677 | +7.27215e-06 | +1.12716e-09 | -7.83226e-08 |
| J1J2/chain_100_P_0.2 | 112 | -0.408572892337 | +1.02058e-05 | +3.29236e-09 | -7.46630e-08 |
| J1J2/chain_100_P_0.3 | 112 | -0.393126575291 | +1.74534e-05 | +2.04703e-08 | -1.69709e-07 |
| J1J2/chain_100_P_0.4 | 112 | -0.380387893433 | +5.34668e-05 | +9.68641e-08 | -3.06567e-07 |
| J1J2/chain_100_P_0.6 | 112 | -0.380808738553 | +8.39480e-05 | +6.63047e-09 | +4.60055e-06 |

### Larger source check

[Comparisons](../research/lattice-correlation-transfer/comparison-big.csv) · [Weights and source observables](../research/lattice-correlation-transfer/predictions-big.csv)

| Target | D | Estimate | Gain vs nearest | Gain vs plain | Gain vs listed |
|---|---:|---:|---:|---:|---:|
| Hubbard/chain_24_O_10_8 | 256 | -0.563098439154 | +7.44725e-04 | +1.47143e-06 | -1.20085e-06 |
| J1J2/chain_100_P_0.1 | 256 | -0.425417391448 | +7.26882e-06 | +1.12472e-09 | -8.55161e-09 |
| J1J2/chain_100_P_0.2 | 256 | -0.408572957379 | +1.02007e-05 | +3.27703e-09 | -9.62108e-09 |
| J1J2/chain_100_P_0.3 | 256 | -0.393126687192 | +1.74400e-05 | +2.05406e-08 | -5.78084e-08 |
| J1J2/chain_100_P_0.4 | 256 | -0.380387928093 | +5.34480e-05 | +9.69908e-08 | -2.71907e-07 |
| J1J2/chain_100_P_0.6 | 256 | -0.380808741803 | +8.39493e-05 | +6.62936e-09 | +4.60380e-06 |

### Quarter-width check after the primary screen

[Comparisons](../research/lattice-correlation-transfer/comparison-small.csv) · [Weights and source observables](../research/lattice-correlation-transfer/predictions-small.csv)

| Target | D | Estimate | Gain vs nearest | Gain vs plain | Gain vs listed |
|---|---:|---:|---:|---:|---:|
| Hubbard/chain_24_O_10_8 | 256 | -0.563099637430 | +4.34192e-05 | +5.71572e-09 | -2.57010e-09 |
| J1J2/chain_100_P_0.1 | 256 | -0.425417394767 | +4.62799e-07 | +4.37939e-12 | -5.23276e-09 |
| J1J2/chain_100_P_0.2 | 256 | -0.408572966624 | +6.54682e-07 | +1.27303e-11 | -3.75597e-10 |
| J1J2/chain_100_P_0.3 | 256 | -0.393126743878 | +1.14578e-06 | +7.91558e-11 | -1.12231e-09 |
| J1J2/chain_100_P_0.4 | 256 | -0.380389217669 | +3.65606e-06 | +3.62241e-10 | +1.01767e-06 |
| J1J2/chain_100_P_0.6 | 256 | -0.380809861086 | +5.24643e-06 | +2.53431e-11 | +5.72309e-06 |

## Replays and failure history

The original 112-multiplet 0.6 run was reproduced from seed with matching hashes. A NumPy contraction agreed within 2e-16 per site. Its D16 compression missed, D24 and D32 passed. The additional four tensor replays below used the narrow grid. At D256 the full repeat matched both stored donor hashes on each ring. The second contraction computes spin correlations directly, including the boundary, independently of the source Hamiltonian matrices. It still shares the source solver.

| Rerun or compression | Recomputed energy | Stored evidence |
|---|---:|---|
| check112 | -0.38080873855289 | [Contraction](../research/lattice-correlation-transfer/raw/check112.json) |
| compact16 | -0.38080151197845 | [Contraction](../research/lattice-correlation-transfer/raw/compact16.json) |
| compact24 | -0.38080740290736 | [Contraction](../research/lattice-correlation-transfer/raw/compact24.json) |
| compact32 | -0.38080810705256 | [Contraction](../research/lattice-correlation-transfer/raw/compact32.json) |
| ring4n112-check | -0.38038916691159 | [Contraction](../research/lattice-correlation-transfer/raw/ring4n112-check.json) |
| ring4n256-check | -0.38038921766910 | [Contraction](../research/lattice-correlation-transfer/raw/ring4n256-check.json) |
| ring6n112-check | -0.38080985889278 | [Contraction](../research/lattice-correlation-transfer/raw/ring6n112-check.json) |
| ring6n256-check | -0.38080986108554 | [Contraction](../research/lattice-correlation-transfer/raw/ring6n256-check.json) |
| ring4n112-D48-check | -0.38038653275503 | [Contraction](../research/lattice-correlation-transfer/raw/ring4n112-D48-check.json) |
| ring4n112-D64-check | -0.38038834932258 | [Contraction](../research/lattice-correlation-transfer/raw/ring4n112-D64-check.json) |
| ring4n112-D80-check | -0.38038891289634 | [Contraction](../research/lattice-correlation-transfer/raw/ring4n112-D80-check.json) |
| ring6n112-D32-check | -0.38080917125789 | [Contraction](../research/lattice-correlation-transfer/raw/ring6n112-D32-check.json) |

The narrow D48 reduction at 0.4 missed. D64 passed narrowly and D80 retained more margin. The first D80 contraction found an orphaned spin sector after truncation. Pruning paths with zero continuation and checking adjacent dimensions fixed it. The float32 replay now promotes stored values to float64 before multiplying Clebsch–Gordan coefficients. A first table read and a first D256 archive read ran before their respective writers finished. The completed files passed on rerun. No partial result entered the comparison.

**Decision.** One primary pass, a second on the closer-source follow-up, zero additional records due solely to weighting. The two Hubbard rectangles triggered the declared fallback. In the primary trial the weight beats the nearest donor by more than 1e-7 on 10/15 rows and plain interpolation on 7/15. Keep both spin candidates as local deterministic results with the compact states for independent use. On the 2D rows, test stronger, compatible source states before increasing the number of interpolated states. The small overlaps and the preference for one endpoint caution against attributing the 2D misses solely to the weighting formula.
