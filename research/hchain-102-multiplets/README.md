# H102 at 1 bohr with 200 spin multiplets

**Research only.** In the open 102-atom STO-6G chain, the [saved spin singlet](P200.tar.xz) contracts to **−34.774008152095 Ha total** or **−0.340921648550 Ha per atom**. This lowers the [archived 121-multiplet DMRG estimate](https://github.com/quantum-many-body-leaderboard/open-problems/blob/ea6dc17ae2e635d432378f30c49e2366bb58d791/submissions/Hchain/chain_102_O_R1_sto6g/2026-12-24_jjoshua2_su2-dmrg/log.txt) by **4.575040 µHa/atom**, and the DMRG estimate for the 90-multiplet submission by **14.871373 µHa/atom**. The trial energy does not establish an exact ground energy or a QMBL score.

The [earlier analysis](../hchain-length-holdout/README.md) identified this cell as the most expensive one to compress. We trained a fresh SU(2) MPS and separately evaluated the saved tensors using a tighter Hamiltonian. Positive gains below mean lower energy. All gain columns use µHa per atom relative to the archived K121 total of −34.773541498 Ha divided by 102.

| MPS | D | Ha per atom | Gain | Forecast | Error |
|---|---:|---:|---:|---:|---:|
| Archived compressed state | 90 | −0.340906777 | −10.296 | | |
| Archived K121 | 121 | −0.340917074 | 0 | | |
| L80 | 80 | −0.340897467 | −19.606 | | |
| L121 control | 121 | −0.340916978 | −0.096 | | |
| L132 | 132 | −0.340918533 | 1.459 | 1.537 | −0.078 |
| L160 | 160 | −0.340920623 | 3.550 | 3.797 | −0.247 |
| L200 | 200 | −0.340921626 | 4.552 | 5.210 | −0.658 |
| P200 after one tight single-site sweep | 200 | −0.340921649 | 4.575 | | |

[Full values](results.csv) · [frozen forecast](https://github.com/jjoshua2/open-problems/blob/10b0e12f85f8359cb20fba994d21167ebe6a8c69/research/hchain-102-multiplets/FORECAST.md) · [training and rechecks](logs/) · [checkpoint digest](SHA256SUMS)

## What changed and what did not

- **Budget dominates this comparison.** Reducing L132 back to 121 with three sweeps reproduces the old 121 estimate within 0.096 µHa/atom. Growing from 160 to 200 gains 1.002 µHa/atom. [One tight single-site sweep](logs/polish.log) at 200 adds just 0.023. These are comparisons of specific states. The schedules differ and the old 121 value is a solver estimate from its log, without the old tensors to re-contract.
- **A cheap forecast gave a useful stopping range.** [Eight old jobs](precursors.csv) give a retrospective compression-loss MAE of 0.256 µHa/atom. For this prospective check only the historical D=60 and 120 loose energies and discarded weights set the power and scale. The 132, 160 and 200 gains all fall within the declared 1 µHa/atom tolerance. The model overpredicts all three and the miss grows with D. These are correlated points on a single chain. The test uses L200 before the additional sweep. Do not use the extrapolation as a lower bound. For a future transfer, run the same check on a different spacing before relying on the power.
- **The state is reproducible.** The [packed file reloaded in a fresh process](logs/normalized.log) at the reported energy. The [spin expansion](logs/spinP200.json) has maximum projected bond dimension 473, squared norm within 3 × 10⁻¹⁵ of one and |⟨S²⟩| below 3 × 10⁻¹⁵. The direct sampler passed [4,096 checks on P200](logs/draws_P200.json) and [4,096 on L200](logs/draws_L200.json). Every draw had 51 electrons of each spin. The largest relative probability discrepancy on P200 was 1.14 × 10⁻¹³.
- **One export failure mattered.** After the single-site sweep the last center tensor was left-fused (K). Direct conversion to spin projections produced incompatible final bond dimensions (4 and 13). Right fusion (S) before conversion fixes it, as does moving the center to site zero. [layout.py](layout.py) uses the first fix on a private copy. The archived tensors already have that layout. The [original reload](logs/reload.log) and the normalized export agree within 4 × 10⁻¹⁴ Ha total.
- **Scoring remains separate.** Upstream [PR #395](https://github.com/quantum-many-body-leaderboard/open-problems/pull/395) used a different compressed state. Its two accelerated estimates combined to −0.34090601 ± 0.00000202 Ha/atom with a tails warning. The table uses its deterministic DMRG value throughout. P200 is a block2 checkpoint for research, with no scorer package, paired verifier measurements or Monte Carlo error bar. Preserve the earlier entry and its measurement history.

## Reproduce

The pinned [instance](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/Hchain/chain_102_O_R1_sto6g.json) supplies the geometry and populations in [instance.json](instance.json). The Hamiltonian includes nuclear repulsion. [chem.integrals](https://github.com/jjoshua2/open-problems/blob/b6833eec2f427b62bfc1b95de19f53789b620a03/verifier/qrec_verify/chem.py) builds symmetric Löwdin integrals. Training used PySCF 2.15.1. A rebuild with 2.15.0 matched the nuclear energy, all 10,404 one-body entries and all 108,243,216 two-body entries with zero maximum absolute difference in this environment. See [integral checks](logs/integrals.log).

From this directory in a fresh checkout, use Python 3.12 on Linux x86-64 with the [packages](requirements.txt) in an isolated environment. Only the libraries from the MKL wheel are needed. Keep the model files and scratch directories local. The environment used here had roughly 10 GiB of RAM. Start with an empty run directory, since the saved operator is a cache for this specific instance.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:${LD_LIBRARY_PATH:-}"
export PYTHONPATH="$(pwd)/../../verifier"
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=5 NT=5
export OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE
mkdir -p run/tmp
python forecast.py
python report.py > replay.csv
diff -u results.csv replay.csv
python check_sampler.py
```

### Check the saved state without training

```sh
sha256sum -c SHA256SUMS
tar -xJf P200.tar.xz -C run/tmp
OMP_NUM_THREADS=1 python spin_check.py run/tmp P200
OMP_NUM_THREADS=1 python born.py run/tmp P200 --count 4096 --seed 1947
python build.py
NT=2 OMP_NUM_THREADS=2 python tight.py
python tight.py P200
```

The first two checks after extraction need no integrals. For bitwise comparison across PySCF versions, switch only PySCF and run `python check_integrals.py` after the cache build. For the pinned verifier implementation use a checkout of b6833eec2f427b62bfc1b95de19f53789b620a03 on PYTHONPATH (its `verifier/` directory). The scripts need the chemistry module only. No scorer was run.

### Repeat the budget experiment from scratch

Use another empty run directory, the same environment and the following commands.

```sh
mkdir -p run/tmp
python build.py
python train.py
NT=2 OMP_NUM_THREADS=2 python tight.py
NT=3 OMP_NUM_THREADS=3 python grow.py L132 121:3
python grow.py L132 160:3
python grow.py L160 200:3
python tight.py L80 L121 L132 L160 L200
NT=2 OMP_NUM_THREADS=2 python recheck.py L121 L160 L200
NT=4 OMP_NUM_THREADS=4 python polish.py
OMP_NUM_THREADS=1 python overlap.py run/tmp L160 run/tmp L200
python layout.py run/tmp P200 run/export
python archive.py run/export P200
```

We ran independent branches concurrently in separate scratch directories with `MPSDIR` and copied the parent files before continuing. Serial replay uses a single directory. Each stage saves a named copy. Parallel reductions, multithreaded diagonalizations and random initialization can affect retraining. Compare saved-state expectations separately from retraining.

### Numerical and sampling checks

- [Training](logs/train.log) used block2 SU(2), total spin zero, one electron per site as the occupancy guess and seed 1947. Two-site budgets were 16, 28 and 40 for four sweeps each, 60 for two, 80 for three, 112 for two and 132 for three. [121 control](logs/control.log) and [160](logs/grow.log) descend independently from 132. [200](logs/next.log) descends from 160. These last three runs each used three sweeps with noise zero. They missed the requested 10⁻⁷ Ha stopping tolerance. The last D=200 sweep changed the local estimate by +3.14 × 10⁻⁷ Ha total. These are budget-limited states.
- The warm operator used integral cutoff 10⁻¹¹ and FastBlockedDisjointSVD cutoff 10⁻⁹. The [comparison operator](logs/pre.log) used 10⁻¹³ and 10⁻¹⁷, matching the [earlier code](https://github.com/jjoshua2/open-problems/tree/46320911f1d13bcf61adc6a511dead6ff32bca56/hchain-mps). We [contracted saved tensors](logs/contractions.log) with H and the identity. For L200 the tight energy is 7.837 µHa/atom lower than the loose final sweep estimate. That difference includes any sweep-versus-saved-state effect. A [fresh operator](logs/tighter.log) with both cutoffs ten times smaller changed each of L121, L160 and L200 by less than 0.000036 µHa/atom. This tests numerical sensitivity. It does not provide a rigorous error bound.
- [Squared overlaps](overlaps.csv) use independent left-to-right contractions after expansion to spin projections. They compare trial states with one another. They give no lower bound on overlap with the unknown ground state.
- The spin check counts balanced occupation strings with a complete path through the retained charge and spin sectors. This is an upper bound on support under a **uniform** balanced start. Block cancellations could reduce it further. For L200 that bound is 1.315%. The historical submission used KeepOne to retain extra sectors. The present training did not.
- [Direct sampling](born.py) sums suffix outer products G from right to left. For a prefix vector v and allowed next-site block A, the weight is (vA) G (vA)ᵀ. Normalizing these weights at each site gives independent draws from the squared wavefunction in exact arithmetic. The float64 check multiplies conditional probabilities in log space and re-evaluates every drawn string from right to left. Occupations are ordered down then up. No amplitude signs or local energies are inferred from these probabilities. The two-site control has equal first blocks but unequal suffix norms and recovers the exact 0.36 and 0.64 probabilities. This utility does not change verifier initialization, replace a required sampler or resolve its qualification gates.
