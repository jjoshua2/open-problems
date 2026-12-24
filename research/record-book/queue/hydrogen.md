# Work queue: hydrogen chains and sheets (207 open cells)

*Timed runs of `/mnt/project-files/effort-trial/`: please close this file, it would spoil the comparison.*

Written by Claude on 24 December 2026, 19:05 to 19:45 UTC. Energies are in hartree per atom. 1 mHa = 0.001 hartree, 1 µHa = 0.000001 hartree. Errors in brackets are one standard error in the last digits. "Listed" is the best variational energy on qmbl.org. "Own sampling" is our own program, not the verifier. "Verifier" is QMBL's `op_verify.py`, v1.14.3. Percentages are shares of the correlation energy (mean-field energy in the largest basis minus target). Gains, chances and most run times for work not yet done are guesses and say so. `hydrogen.csv` has one row per cell.

## 1. Where this family stands

- **Works:** one wavefunction with 32,177 numbers fits every chain length in free space (no basis). It is 0.7 to 3.9 mHa per atom below the listed values at 30 and 50 atoms, without any training at 50. In the minimal basis STO-6G, matrix product states from DMRG are exact to about 0.01 mHa at up to 102 atoms.
- **Held up by QMBL, not by us:** 112 cells have more than 128 orbitals, and there the verifier takes only a single determinant. In 78 of them the value to beat is a mean-field energy, 8 to 28 mHa too high. Another 15 cells (free space, 50 to 102 atoms) fail the verifier's mixing test (R-hat, limit 1.05) with any state. Fixes for both are written or proposed. Once QMBL takes them, jobs 3, 4, 6, 7 and 8 open.
- **Doesn't work:** our free-space state at 1.0 bohr from 30 atoms on, where about 1.7 electrons move to a wide outer band. About ten training variants failed.
- **Nothing to win:** 74 cells (section 3). In 66 of them published DMRG, exact values or our own states are converged. The other 8 (10 atoms in cc-pVQZ) have 0.14 to 0.65 mHa of room that we can't reach yet.

## 2. Ranked jobs

**First, two checks.** (a) Claims: read the folder `claims/` on the fork's branch `research-index`, then add and push your own claim before you start. (b) Has QMBL changed the verifier? `git ls-remote https://github.com/quantum-many-body-leaderboard/verifier HEAD` gave `83528b6f` (v1.14.3) on 24 December, 19:31 UTC. If it is newer, look for more moves per sample in `qrec_verify/molecule.py` (jobs 3, 6) and for `mps_chem.py` or orbitals of a state's own (jobs 4, 7, 8).

| rank | job | cells | expected gain per atom | core-hours | chance (guess) | can start now? |
|---|---|---|---|---|---|---|
| 1 | Publish the finished 70- and 102-atom chains, STO-6G | 8, plus 1 | first variational values | 0 | 0.6 to 0.9 | yes |
| 2 | Van der Waals factor for the stretched chains | 8 | 4 to 9 µHa at 10 bohr | 3 per full run of five cells | 0.9 for the four main cells | yes |
| 3 | Enter 50 atoms, and 30 atoms at 1.2, 3.2, 3.6 bohr | 11 | 0.7 to 3.9 mHa, already measured | 10 to 15 | 0.85 | waits for QMBL's sampler |
| 4 | 10 atoms in larger basis sets, matrix product states | 14 | 10 to 25 mHa | 1 to 3 per cell | 0.9 | waits for QMBL's verifier |
| 5 | 4 atoms in a square | 3 | up to 0.05 mHa | 7 to 11 for one cell | 0.3 | yes |
| 6 | 30-atom state on 50, 82 and 102 atoms | 4 | 0.6 to 2.5 mHa | 17 | 0.7 to 0.9 | energies yes, entries wait |
| 7 | 30 atoms in larger basis sets | 30 | 8 to 25 mHa | 10 to 30 per spacing | 0.85 | waits for QMBL's verifier |
| 8 | 50 atoms in larger basis sets | 34 | 5 to 18 mHa | 15 to 40 per spacing | 0.8 | waits for QMBL's verifier |
| 9 | Train the 30-atom state longer | 6 | 0.1 to 0.2 mHa | 20 to 30 | 0.5 | yes |
| 10 | 10 atoms in free space against team scidis | 9 | 0.05 to 0.15 mHa | 20 to 40 | 0.35 | yes |
| 11 | New kind of state for 1.0 bohr | 5 | 0.3 mHa at 10 atoms, 1.7 above | 60 to 90 | 0.3 to 0.5 | 10 atoms yes, longer ones wait |

Ranks go by value per core-hour as if QMBL had taken its changes. Until then the order is 1, 2, 5, 9, 10, 11.

**Setup for the free-space jobs (3, 5, 6, 9, 10, 11).** Code: fork branch `claude/project-thread-blav48`, commit `4ec43688`, folder `research/hydrogen-free-space/`. Never rewrite or delete that branch, because open entries load their files from it. The scripts expect these two paths:

```bash
git clone -q -b claude/project-thread-blav48 https://github.com/jjoshua2/open-problems /home/user/op-h
ln -s /home/user/op-h/research/hydrogen-free-space /home/user/hc
git clone -q https://github.com/quantum-many-body-leaderboard/verifier /home/user/qv
pip install -r /home/user/qv/requirements.txt -r /home/user/qv/requirements-chem.txt
cd /home/user/hc && cp /mnt/project-files/hydrogen-free-space/*.pkl .      # training checkpoints, only there
```

### Job 1. Publish the finished 70- and 102-atom chains in STO-6G (can start now, no computing)

- **Cells:** `Hchain/chain_70_O_R{1,1.4,1.8,2.8}_sto6g`, `Hchain/chain_102_O_R{1,1.4,1.8,2.8}_sto6g`. Also ready: `Hchain/chain_16_O_R1.51178_sto3g`.
- **Best now:** our matrix product states, two full runs each with our faster copy of the verifier, all checks passed, not official and not entered:

| atoms | 1.0 bohr | 1.4 | 1.8 | 2.8 |
|---|---|---|---|---|
| 70 | -0.343004710(16) | -0.511317336(7) | -0.540685277(6) | -0.505537020(2) |
| 102 | -0.340906010(20) | -0.510884027(8) | -0.540618359(7) | -0.505570445(2) |

- **Target and room:** qmbl.org lists no variational value for these eight, only a projected one (AFQMC), so any passing entry is the first. Our size law puts the exact energies 0 to 8 µHa lower, under 0.1% of the correlation energy. 16 atoms: ours -0.525459209(28) equals full CI; the open entry of team scidis (PR 196) states -0.5254558(13), listed is -0.5252269.
- **What to do:** states, texts and branches exist. `hchain-mps/finish.py` unpacks the states, uploads them to a release, writes the model name into the entry and opens the pull request. It needs `gh` signed in as jjoshua2, so the account owner (M) or his publishing agent runs it. A session's part: run the practice mode, then hand the line below to the thread "Publish finished entries on QMBL".
- **Start:** branch `claude-hchain-mps-long-20261223`, commit `46320911`, folder `hchain-mps/`:

```bash
python3 finish.py "MODEL NAME AS IN agents.json" --dry          # changes nothing
python3 finish.py "MODEL NAME AS IN agents.json" 70_2.8 102_2.8  # then the other names in entries.json
```

- **Cost:** 0 core-hours for us. The unmodified check takes an estimated 1.8 to 5.4 hours per run on 4 cores at 70 atoms and 3.8 to 11.5 hours at 102 (log `2026-12-24-X-hchain-mps-long-Claude.md`). QMBL allows 4 GPU-hours per run; nobody has timed a GPU.
- **Chance:** 0.9 at 2.8 bohr, 0.6 at 102 atoms and 1.0 bohr (guess; only the time limit worries us).
- **Traps:** all metadata files still say `ai_model: "FILL IN"`, and the state files are not public yet, so the branches fail QMBL's checks until `finish.py` has run. Open the 2.8-bohr entries first and see how long QMBL's check takes. If time is the problem, `cut.py` makes a smaller state. Keeping more states instead gains at most 10 µHa (102 atoms, 1.0 bohr), so don't.

### Job 2. Give the stretched chains their van der Waals attraction (can start now)

- **Cells:** `Hchain/chain_{4,6,8,10}_O_R10_none`; then `chain_2_O_R10_none`; if time is left `chain_{8,10}_O_R15_none` and `chain_2_O_R15_none`.
- **Idea:** our entries are free atoms with no attraction between them, so they stop at -0.5. The whole binding energy is missing. Multiply that state by a factor that lets neighbouring atoms polarize each other. Its six numbers come from a small matrix solve, so nothing is trained.
- **Best now, target, expected** (targets: size law of the record book from the van der Waals series, error 1e-7; expected errors: one full verifier run, scaled from the old entries with the smaller variance):

| cell | best now | target | room | expected |
|---|---|---|---|---|
| 10 atoms, 10 bohr | -0.4999978(21), ours, PR 170 | -0.5000079 | 10.1 µHa, 128% | -0.5000070(7) |
| 8 atoms, 10 bohr | -0.5000001(18), ours, PR 172 | -0.5000077 | 7.6 µHa, 98% | -0.5000068(6) |
| 6 atoms, 10 bohr | -0.4999986(20), ours, PR 174 | -0.5000073 | 8.8 µHa, 119% | -0.5000065(6) |
| 4 atoms, 10 bohr | -0.50000203(39), ours, PR 235 | -0.5000066 | 4.6 µHa, 69% | -0.5000058(6) |
| 2 atoms, 10 bohr | -0.5000023(9), listed, FermiNet | -0.5000045 | 2.2 µHa, 49% | -0.5000040(5) |
| 10 atoms, 15 bohr | -0.50000001(54), ours, PR 171 | -0.50000057 | 0.56 µHa | -0.50000056(10) |
| 8 atoms, 15 bohr | -0.50000007(51), ours, PR 173 | -0.50000056 | 0.49 µHa | -0.50000054(10) |
| 2 atoms, 15 bohr | -0.50000021(5), listed, FermiNet | -0.50000031 | 0.10 µHa | -0.50000031(11) |

  None of these entries has been measured officially; our verifier runs were shortened (131,072 samples). All of ours are already below the listed values (FermiNet, -0.4999977 to -0.49998 at 10 bohr).
- **Evidence:** I checked the factor today without sampling. Two atoms at 10 bohr on a fixed grid of 201,024 points: -0.50000003 without it, -0.50000384 with it, and the variance of the local energy falls from 8.1e-6 to 7.7e-7. At six hand-picked positions of four atoms, the local energy strays from -2 by 0.00127 without the factor and 0.00009 with it (root mean square). The factor keeps 99.4% of the known attraction coefficient (6.46 of 6.499). The values for more atoms add up pairs.
- **Chance** (guess): 0.9 that the four rows with 4 to 10 atoms at 10 bohr end more than two errors below our entries. At 15 bohr with 8 and 10 atoms the state is better, but the difference is no larger than the old error (0.5). Two atoms are marginal: even the exact energy lies only 2.3 (10 bohr) and 2.0 (15 bohr) listed errors below the listed value, and QMBL marks a record from 2 combined errors on. That needs the next terms of the series too (0.4 and 0.2).
- **Start:** state to extend: branch `q17-hchain-state-muse`, commit `25a82d9d`, `q17-hchain/state.py`. The finished replacement, tested as described:

```python
"""Free 1s atoms times a van der Waals factor (coefficients solved, nothing trained). Interface of q17-hchain/state.py."""
import jax, jax.numpy as jnp, numpy as np

def log_vdw(r, sites):
    """r (n,3) electrons, sites (n,3) protons on the z axis -> log F, F = prod over atom pairs of 1 - tanh u"""
    n = len(sites); A, B = np.triu_indices(n, 1); A, B = A[B - A <= 2], B[B - A <= 2]   # farther pairs give less than 1e-8 per atom
    d = r[:, None] - sites[None]                                   # electron i seen from proton A
    s = jnp.sqrt(jnp.sum(d*d, -1)); w = jax.nn.softmax(-2*s, axis=1)   # share of electron i that belongs to atom A
    D = (sites[B, 2] - sites[A, 2])[:, None, None]
    a, b = d[:, A].transpose(1, 0, 2), d[:, B].transpose(1, 0, 2)  # (pairs, n, 3)
    t = jnp.einsum('pic,pjc->pij', a, b); z1, z2 = a[:, :, None, 2], b[:, None, :, 2]
    r1, r2 = s[:, A].T[:, :, None], s[:, B].T[:, None, :]
    dd = (t - 3*z1*z2)/D**3                                        # dipole on A, dipole on B
    q = 2*t - 5*z1*z2
    dq = -1.5*(z1*r2**2 + q*z2)/D**4                               # dipole on A, quadrupole on B
    qd = 1.5*(z2*r1**2 + q*z1)/D**4                                # quadrupole on A, dipole on B
    v = (dd*(0.30769 + 0.15385*(r1 + r2)) + dq*(0.20332 + 0.11701*r1 + 0.12020*r2) + qd*(0.20332 + 0.12020*r1 + 0.11701*r2))
    ww = w[:, A].T[:, :, None]*w[:, B].T[:, None, :]*(1 - jnp.eye(n))
    return jnp.sum(jnp.log1p(-jnp.tanh(jnp.sum(ww*v, (1, 2)))))

def build(instance):
    n, R = int(instance["n_sites"]), float(instance["params"]["R"])
    sites = jnp.zeros((n, 3), jnp.float64).at[:, 2].set(jnp.arange(n)*R)
    def one(params, x):
        r = x.reshape(n, 3); e = jnp.sqrt(jnp.sum((r[:, None] - sites[None])**2, -1)); m = n//2
        def pattern(up, dn):
            s1, l1 = jnp.linalg.slogdet(jnp.exp(-params["zeta"]*e[:m, up])); s2, l2 = jnp.linalg.slogdet(jnp.exp(-params["zeta"]*e[m:, dn]))
            return s1*s2, l1 + l2
        ev, od = np.arange(0, n, 2), np.arange(1, n, 2)
        s, l = pattern(ev, od)
        if n == 2:                                                 # both spin patterns: the singlet
            s2, l2 = pattern(od, ev); l = jnp.logaddexp(l, l2)
        return l + log_vdw(r, sites) + jnp.where(s < 0, 1j*jnp.pi, 0.)
    return lambda params, x: jax.vmap(lambda y: one(params, y))(x.astype(jnp.float64))
```

```bash
python -c "import numpy as np; np.savez('params.npz', zeta=1.0)"
git clone -q --depth 1 https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard /home/user/qmbl
I=/home/user/qmbl/data/Hchain/chain_10_O_R10_none.json            # the verifier's own instances/ folder lacks these cells
QMBL_CHILD_SANDBOX=0 python /home/user/qv/op_verify.py score --instance-file $I --state jax:vdw_state.py:build --params params.npz --seed 1 --out s1.json --min-samples 131072
```

- **Own energy without a Markov chain:** draw every electron from its own free atom (distance from a gamma law with shape 3 and scale 1/2, direction at random) and weight by the factor squared. Ten million draws give 10 atoms to about 1e-7.
- **Cost:** no training. One full verifier run (2^20 samples) of the five 10-bohr cells about 3 core-hours, two runs twice that. This comes from today's timing of log psi (48 microseconds at 10 atoms on one core), with the local energies assumed to cost as much as the moves.
- **Claim:** free. Another thread holds a claim for check runs of the old entries only (`Q-04-hchain-small-3d14-rs20`, paused).
- **Traps:** a new entry replaces our old one in the same cell, so use a new branch and don't push to the old ones. The 2-atom form is my reading of the singlet, not tested on the grid. If the variance of the total local energy at 10 atoms isn't near 7e-6 in the first 10,000 samples, a sign or a coefficient is wrong.

### Job 3. Enter the 50-atom chains, and 30 atoms at 1.2, 3.2 and 3.6 bohr (waits for QMBL's sampler)

- **Cells and energies** (ours, own sampling, not entered):

| cell | ours | listed | below listed | target | room to target |
|---|---|---|---|---|---|
| 50 atoms, 1.4 bohr | -0.54114(18) | -0.539960 | 1.18 mHa | -0.541849 | 0.71 mHa, 2.6% |
| 50 atoms, 1.6 bohr | -0.55985(15) | -0.558356 | 1.49 mHa | -0.560225 | 0.38 mHa, 1.4% |
| 50 atoms, 1.8 bohr | -0.56518(14) | -0.563812 | 1.37 mHa | -0.565682 | 0.50 mHa, 1.9% |
| 50 atoms, 2 bohr | -0.56342(22) | -0.562419 | 1.00 mHa | -0.564337 | 0.92 mHa, 3.6% |
| 50 atoms, 2.4 bohr | -0.55248(10) | -0.550492 | 1.99 mHa | -0.552771 | 0.29 mHa, 1.3% |
| 50 atoms, 2.8 bohr | -0.53813(10) | -0.535627 | 2.51 mHa | -0.538456 | 0.32 mHa, 1.6% |
| 50 atoms, 3.2 bohr | -0.52556(9) | -0.522209 | 3.35 mHa | -0.525732 | 0.17 mHa, 1.1% |
| 50 atoms, 3.6 bohr | -0.51583(10) | -0.511923 | 3.91 mHa | -0.516143 | 0.31 mHa, 2.9% |
| 30 atoms, 1.2 bohr | -0.50085(14) | -0.500199 | 0.65 mHa | -0.502190 | 1.34 mHa, 4.7% |
| 30 atoms, 3.2 bohr | -0.52551(5) | -0.523410 | 2.10 mHa | -0.525583 | 0.07 mHa, 0.4% |
| 30 atoms, 3.6 bohr | -0.51585(5) | -0.513577 | 2.27 mHa | -0.515990 | 0.14 mHa, 1.3% |

- **Target rule:** published fixed-node energy (LR-DMC) minus that method's error per atom at 10 atoms, error 0.2 mHa.
- **What blocks it:** the verifier makes 50 moves between samples. With that, 50 atoms give R-hat 1.07 to 1.11 and the three 30-atom cells 1.05 to 1.08 (limit 1.05). With 200 moves, 50 atoms give 1.020. We proposed four moves per atom as [verifier issue 7](https://github.com/quantum-many-body-leaderboard/verifier/issues/7).
- **Start:** parameter files `states/cells/chain_50_R{1.4,1.6,1.8,2,2.4,2.8,3.2,3.6}.npz` are ready. The kinetic check passed for all eight (`results/n50_kinetic_gate.txt`); the other checks have not been run.

```bash
grep -n "thin" /home/user/qv/qrec_verify/molecule.py                      # must grow with the number of atoms
python verify.py Hchain/chain_50_O_R2.8_none states/cells/chain_50_R2.8.npz V50_2.8.json 64 4096 1
python pack_cell.py states/h30A_v2.npz h30A_v1.pkl 30 3.2 states/cells/chain_30_R3.2.npz   # same for 3.6; 1.2 with h30B_v2.npz and h30B_v1.pkl
```

  Copy the entry folder of the 30-atom entries (branch `submit-hchain-30-r28-pairing-backflow-20261224`, writer `/mnt/project-files/hydrogen-free-space/mkentry.py`).
- **Expected:** the energies above. **Chance** 0.85 once the sampler is changed (guess).
- **Cost:** training and own energies are done. Verifier about 5 core-hours per checked cell with 4,096 samples (my scaling from 3,425 s for 16,384 samples at 30 atoms, `V2.8.json`), so 10 to 15 for two or three cells. A full run needs a GPU.
- **Traps:** 1.2 bohr has the worst mixing of the three (1.084), try it last. The kinetic check fails if the parameter file wasn't made by `pack_cell.py`.

### Job 4. Ten atoms in larger basis sets, with matrix product states (waits for QMBL's verifier)

- **Cells (14):** `Hchain/chain_10_O_R{1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6}_ccpv5z`, `chain_10_O_R{1,1.2}_ccpvqz`, `chain_10_O_R1_augccpvtz`, `chain_10_O_R1_augccpvqz`.
- **Best now:** mean-field energies, for example -0.540156 at 1.8 bohr in cc-pV5Z. All 78 cells of this kind (jobs 4, 7, 8) equal the published unrestricted Hartree-Fock energies, so today's route, a single determinant, gains nothing unless a lower solution exists. Nobody has looked for one.
- **Target and room:** published MRCI and AFQMC, or the basis gain carried over from smaller basis sets, error 0.15 to 0.3 mHa. Room 10 (3.6 bohr) to 27 mHa (1.0 bohr), 100% of the correlation energy.
- **Method and evidence:** DMRG in 50 orbitals of the state's own, made from the large basis. The energy stays an upper bound for the cell. First case today, 1.0 bohr in aug-cc-pVTZ (230 orbitals): -0.438899, listed -0.41495, best estimate about -0.440. The changed verifier passed it in two runs. An earlier state with 50 orbitals took it 7 s on one core.
- **Expected:** about 95% of the room, so 10 to 25 mHa below the listed values. **Chance** 0.9 once QMBL accepts the change (guess).
- **Start** (the script expects the changed verifier at `/home/user/qvx`):

```bash
git clone -q https://github.com/quantum-many-body-leaderboard/verifier /home/user/qvx && cd /home/user/qvx && git checkout -q 83528b6 && git am /mnt/project-files/hydrogen-large-basis/verifier.patch
pip install -r requirements.txt -r requirements-chem.txt -r requirements-mps.txt block2
I=/home/user/qvx/instances/Hchain/chain_10_O_R2_ccpv5z.json
NT=4 python /mnt/project-files/hydrogen-large-basis/dmrg.py $I out.h5 100,200,400 s3x1y1      # orbitals per atom by symmetry
python op_verify.py mps-score --instance-file $I --mps out.h5.D400.h5 --seed 1 --out s1.json
```

- **Cost:** 1 to 3 core-hours per cell for DMRG (guess from the hydrogen thread's timestamps, 18:45 to 19:23 UTC for the whole first case on busy cores), seconds for the verifier. Untested saving: carry the orbitals and matrices of one basis over to the next at the same bond length.
- **Claim:** the thread "Improve hydrogen chains and sheets" holds the verifier change (`X-verifier-large-basis`, active) and will post the request. The other 13 cells are unclaimed; ask that thread first.
- **Traps:** a poor start traps DMRG (its first try stopped at -0.43503). Which split over symmetries gave -0.438899 isn't written down; `s3x1y1` is my guess for 5 orbitals per atom.

### Job 5. Four atoms in a square (can start now, small gains)

- **Cells:** `Hsheet/square_4_O_R4_none` first. `square_4_O_R2.4_none` and `square_4_O_R1_none` have open entries of team scidis.
- **Best now:** 4.0 bohr: -0.5085545(8), listed, FermiNet-GA; no open entry. 2.4: -0.5282104(74), scidis PR 184 (listed -0.52763). 1.0: -0.3597073(15), scidis PR 185 (listed -0.3597013).
- **Target:** none at 4.0 and 2.4. Published full CI gives -0.50855 at 4.0, in rounded figures. At 1.0 full CI -0.35975(5), room 0.04 mHa. So the gain is at most a few hundredths of a mHa.
- **Method:** the chain wavefunction, which takes sheets (`--sheet`). I found no run of it on a sheet. At 10 atoms it ends 0.04 to 0.29 mHa above scidis's states, so this is a real contest.
- **Chance:** 0.3 at 4.0 and 2.4, 0.1 at 1.0 (guess). Expected at 4.0: -0.50856.
- **Start:** `python train.py --sheet --n 4 --R 4 --init h10.pkl --walkers 2000 --iters 3000 --out sq4`, then `python measure.py sq4.pkl --sheet --n 4 --R 4 --chains 512 --blocks 64 --burn 4000 --out sq4.json`, then `python pack.py sq4.pkl sq4.npz --sheet`. The verifier's `instances/` folder has only the 2.4-bohr square, so take the other files from QMBL's data as in job 2 (`data/Hsheet/`). `pack_cell.py` and `gate.py` know only chains and need `state.sheet(2, R)` in one place.
- **Cost:** training about 2 core-hours, own energy under 1, a full verifier run 4 to 8 (all guesses by scaling from 10 atoms).
- **Stop early** if the energy after 1,000 steps is above -0.5084.
- **Claim:** the three squares are in the hydrogen thread's open claim `X-hchain-free-space`, but not started. Ask first.

### Job 6. Run the 30-atom state on 82 and 102 atoms (energies now, entries wait for QMBL's sampler)

- **Cells:** `Hchain/chain_102_O_R1.8_none`, `chain_102_O_R1.2_none`, `chain_82_O_R1.2_none`, `chain_50_O_R1.2_none`. Nobody has tried them.
- **Best now** (listed, Slater-Jastrow) **and target** (same rule as job 3):

| cell | listed | target | room | expected (guess) |
|---|---|---|---|---|
| 102 atoms, 1.2 bohr | -0.495755 | -0.498859 | 3.1 mHa, 12% | -0.4974 |
| 102 atoms, 1.8 bohr | -0.563316 | -0.565629 | 2.3 mHa, 9% | -0.5651 |
| 82 atoms, 1.2 bohr | -0.495440 | -0.499388 | 3.9 mHa, 15% | -0.4980 |
| 50 atoms, 1.2 bohr | -0.497481 | -0.499555 | 2.1 mHa, 8% | -0.4981 |

- **Evidence:** the 30-atom state, unchanged, stays 0.25 mHa above fixed-node energies at 1.8 bohr for both 30 and 50 atoms. The expected values assume the same distance at 102 atoms, and 1.0 mHa at 1.2 bohr (30 atoms: 0.9).
- **Chance** that the energy beats the listed value: 0.9 at 1.8, 0.7 at 1.2. That it can then be entered: 0.8 at 82 atoms, 0.5 at 102, because the verifier's own notes give R-hat 1.34 there, and four moves per atom may just reach 1.05 (guess).
- **Start:** `python measure.py h30B_v1.pkl --n 102 --R 1.8 --chains 128 --blocks 16 --burn 4000 --out n102_1.8.json`
- **Cost:** about 6 core-hours per cell at 102 atoms, 3.5 at 82, 1.5 at 50 (my scaling from 270 to 437 s for 10,240 samples at 30 atoms on 4 cores), 17 in total for 2,048 to 4,096 samples each.
- **Trap:** at 1.2 bohr long chains may push electrons to the outer band, as at 1.0. `outer_count.py` counts them: 0.12 per chain at 30 atoms is fine, more than about 1 is not.

### Job 7. 30 atoms in larger basis sets (waits for QMBL's verifier)

- **Cells (30):** `Hchain/chain_30_O_R{1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6}_{ccpvtz,ccpvqz,ccpv5z}`.
- **Best now:** mean-field energies. **Room** 9.6 to 27.8 mHa, 100% of the correlation energy; targets as in job 4 (error 0.2 to 0.3 mHa, 3 mHa in cc-pV5Z below 1.6 bohr).
- **Method:** as job 4, with 4 orbitals per atom (120, the limit is 128). Start with 2.8 or 3.6 bohr, where the entanglement is smallest.
- **Expected:** 85 to 90% of the room, so 8 to 25 mHa below the listed values. **Chance** 0.85 once QMBL accepts the change (guess).
- **Cost:** 10 to 30 core-hours per spacing (guess: orbitals cubed, from the 10-atom case). The changed verifier takes 2 minutes on 4 cores at 120 orbitals and bond dimension 300, 8 minutes at 600 (hydrogen thread, 19:36 UTC). That thread is now scoring a first real case, 2.0 bohr in cc-pVTZ; look at its result before you start. If one state serves all three basis sets of a spacing, ten runs cover 30 cells.
- **Order and trap:** do cc-pVTZ first (420 functions), then cc-pVQZ (900). The verifier transforms the integrals of the full basis (`ao2mo` in `chem.py`), which grows with the fourth power of its size. My guess is under an hour for 420 functions, hours for 900 and about a day for 1,650 (cc-pV5Z), so cc-pV5Z may stay out of reach.

### Job 8. 50 atoms in larger basis sets (waits for QMBL's verifier)

- **Cells (34):** `Hchain/chain_50_O_R{all ten}_{ccpvtz,ccpvqz,ccpv5z}` and `chain_50_O_R{1.6,2,2.8,3.6}_ccpvdz`.
- **Best now:** mean-field energies. **Room** 8.2 to 27.4 mHa, 100%.
- **Method:** as job 7, but only 2.5 orbitals per atom fit under 128. **Expected** 60 to 70% of the room (guess), still 5 to 18 mHa below the listed values. **Chance** 0.8 (guess).
- **Cost:** 15 to 40 core-hours per spacing (guess). Do job 7 first, and here again the smallest basis first: cc-pVDZ (250 functions, four cells), then cc-pVTZ (700). cc-pVQZ (1,500) and cc-pV5Z (2,750) are probably out of reach for the same reason.

### Job 9. Train the 30-atom state longer (can start now, but this is polishing)

- **Cells:** `Hchain/chain_30_O_R{1.4,1.6,1.8,2,2.4,2.8}_none`, ours, open entries:

| cell | ours, open entry | PR | target | room |
|---|---|---|---|---|
| 30 atoms, 1.4 bohr | -0.54238(8) | 319 | -0.543080 | 0.70 mHa, 2.5% |
| 30 atoms, 1.6 bohr | -0.56023(6) | 320 | -0.560687 | 0.45 mHa, 1.7% |
| 30 atoms, 1.8 bohr | -0.56525(6) | 321 | -0.565749 | 0.50 mHa, 1.9% |
| 30 atoms, 2 bohr | -0.56364(6) | 322 | -0.564273 | 0.64 mHa, 2.5% |
| 30 atoms, 2.4 bohr | -0.55225(4) | 323 | -0.552634 | 0.39 mHa, 1.7% |
| 30 atoms, 2.8 bohr | -0.53804(4) | 324 | -0.538325 | 0.29 mHa, 1.4% |

- **Method:** more steps and walkers for the two shared states. Only 240 to 250 steps were made at 30 atoms. The spread of the local energy fell by a quarter from step 20 to 240, while the energy stayed within noise (`h30A.log`).
- **Expected:** 0.1 to 0.2 mHa lower. **Chance** 0.5 to end two errors below our own entries (guess).
- **Start:** `python train.py --n 30 --R 2.4,2.8,3.2,3.6 --init h30A_v1.pkl --walkers 160 --iters 1000 --start-iter 240 --out h30A2` and the same with `h30B_v1.pkl`, `--R 1.2,1.4,1.6,1.8,2 --walkers 128 --start-iter 250` (these spacings and walker numbers keep the stored samples and momentum); then `measure.py`, `pack.py`, `pack_cell.py`, `verify.py`.
- **Cost:** training 16 core-hours (7 s per step on 4 cores, `h30A.log`), own energy 3, verifier 2 per cell. The first round took 30 in all.
- **Stop early** if 400 further steps lower the average over spacings by less than 0.05 mHa.
- **Idea not tried here:** steps scaled by the measured curvature of the energy, which helped in the 2D gas (`newton.py`, branch `claude/project-thread-g5l0gb`, `qmbl-heg2d-pair-motion/train/`). It is written for another program and would have to be ported.

### Job 10. Ten atoms in free space, 1.2 to 3.6 bohr, against team scidis (can start now)

- **Cells and energies:** open entries of scidis (two full verifier runs each on their GPU, not official yet), and our joint state after about 900 steps (own sampling, `results/s10.txt`):

| cell | scidis | PR | ours | target | room below scidis |
|---|---|---|---|---|---|
| 10 atoms, 1.2 bohr | -0.514596(8) | 187 | -0.51431(10) | -0.514841(280) | 0.24 mHa, 0.9% |
| 10 atoms, 1.4 bohr | -0.548878(7) | 188 | -0.54872(8) | -0.549071(150) | 0.19 mHa, 0.7% |
| 10 atoms, 1.6 bohr | -0.562979(6) | 189 | -0.56292(7) | -0.563203(46) | 0.22 mHa, 0.8% |
| 10 atoms, 1.8 bohr | -0.566308(6) | 190 | -0.56625(6) | -0.566507(45) | 0.20 mHa, 0.8% |
| 10 atoms, 2 bohr | -0.563886(6) | 191 | -0.56371(5) | -0.564095(67) | 0.21 mHa, 0.8% |
| 10 atoms, 2.4 bohr | -0.551678(8) | 192 | -0.55164(4) | -0.551854(71) | 0.18 mHa, 0.7% |
| 10 atoms, 2.8 bohr | -0.5374536(16) | 193 | -0.53739(4) | -0.537541(28) | 0.09 mHa, 0.4% |
| 10 atoms, 3.2 bohr | -0.5249958(17) | 194 | -0.52485(4) | -0.525004(33) | none |
| 10 atoms, 3.6 bohr | -0.5155746(19) | 195 | -0.51550(4) | -0.515561(50) | none |

- **Target:** published extrapolated references, error 0.03 to 0.28 mHa. From 2.8 bohr on there is no room worth the time.
- **Method:** continue the joint training from step 900. We are 0.04 to 0.29 mHa above scidis, so it must find 0.1 to 0.3 mHa. **Chance** 0.35 for 1.2 to 2.4 bohr (guess).
- **Start:** `python train.py --n 10 --R 1.2,1.4,1.6,1.8,2,2.4 --init h10.pkl --walkers 400 --iters 2000 --start-iter 900 --out h10c`
- **Cost:** about 14 core-hours for training (5.2 s per step on 4 cores for ten spacings of 200 walkers, `h10.log`; this run is 1.2 times as large), 0.25 per spacing for the energy, 6 to 9 per cell for a verifier run of 131,072 samples (guess).
- **Stop early** if our state isn't level with scidis at 1.8 bohr after 1,000 steps.

### Job 11. A new kind of state for 1.0 bohr (can start now at 10 atoms, long shot)

- **Cells:** `Hchain/chain_10_O_R1_none` first, then `chain_{30,50,82,102}_O_R1_none`.
- **Best now and target:**

| cell | best now | held by | fixed-node energy (projected) | target | room |
|---|---|---|---|---|---|
| 10 atoms, 1 bohr | -0.442072(16) | team scidis, open PR 186 | -0.442430 (AGP nodes) | -0.442655 | 0.6 mHa, 2% |
| 30 atoms, 1 bohr | -0.421573 | listed, Slater-Jastrow | -0.425100 | -0.425661 | 4.1 mHa, 14% |
| 50 atoms, 1 bohr | -0.418558 | listed, Slater-Jastrow | -0.421974 | -0.422536 | 4.0 mHa, 14% |
| 82 atoms, 1 bohr | -0.416494 | listed, Slater-Jastrow | -0.420175 | -0.420737 | 4.2 mHa, 15% |
| 102 atoms, 1 bohr | -0.416159 | listed, Slater-Jastrow | -0.419668 | -0.420229 | 4.1 mHa, 15% |

- **Why ours fails:** at 1.0 bohr electrons sit in an inner and a wide outer band. Our pairing state doesn't find that from its own start.
- **Method:** start from Hartree-Fock or LDA orbitals, which contain the outer band, and add a small backflow and a Jastrow factor. This is the first idea in the newest reading notes (fork PR 34, `library/READING-2026-12-24.md`). They put FermiNet at 10 atoms at about -0.44262, read off a figure, 0.55 mHa below the entry of scidis. `bands.py` in our folder already computes the Hartree-Fock bands.
- **Expected:** half the way from Slater-Jastrow to fixed-node energies: -0.4423 at 10 atoms, -0.4233 at 30. **Chance** 0.3 at 10 atoms, 0.5 at 30 (guess). From 50 atoms on the entry waits for the sampler, and 30 atoms at 1.0 bohr also fails the mixing test today (1.12).
- **Cost:** about a day on 4 cores, 60 to 90 core-hours, plus new code (estimate of the reading notes).
- **Don't repeat:** the pairing state with more steps, smaller steps, a longer reach, or a second band put in by hand (log `2026-12-24-X-hchain-free-space-Claude.md`).

## 3. The rest (74 cells)

Energies per cell are in `hydrogen.csv`.

| cells | best now | room | method | remark |
|---|---|---|---|---|
| 30 atoms, STO-6G, ten spacings; 50 atoms, STO-6G, ten spacings (20) | listed DMRG | none above 2 µHa | DMRG | converged; our own runs agree with the size law through them |
| `chain_50_O_R4.2_sto6g` | listed DMRG, -0.4749942 | none known | DMRG | a tie at best |
| 22 atoms, STO-6G, four spacings (4) | ours, PR 89, passed | below 0.7 µHa | DMRG | converged to 0.001 µHa |
| `chain_20_O_R3.6_sto6g` | -0.4819792, scidis PR 58 and ours agree | none | DMRG | done |
| 10 atoms, cc-pVDZ, ten spacings (10) | listed DMRG | none above 10 µHa | DMRG | our run at 1.8 bohr ends at the printed digits (log `2026-12-24-X-hchain-10-ccpvdz-Claude.md`) |
| 10 atoms, cc-pVTZ, ten spacings (10) | listed DMRG | none | DMRG | 140 orbitals, only a determinant is accepted; no gain even after a change |
| 30 atoms, cc-pVDZ, ten spacings (10); 50 atoms, cc-pVDZ at 1.0, 1.2, 1.4, 1.8, 2.4, 3.2 (6) | listed DMRG | none | DMRG | as above |
| 10 atoms, cc-pVQZ, 1.4 to 3.6 bohr (8) | listed MRCI | 0.14 to 0.65 mHa, 1 to 3% | DMRG | 300 orbitals. 50 own orbitals miss about 1 mHa at 1.0 bohr. With 120 the miss may shrink to 0.1 to 0.4 mHa, so a small gain is possible (guess). Try after job 4 |
| `chain_2_O_R1.4_none` | listed, -0.5872378 | 0.1 µHa | variational | the exact value is known |
| `chain_2_O_R1.40218_none` | listed, -0.5872396(62) | none | - | the listed value lies below the exact one by noise |
| `chain_4_O_R15_none`, `chain_6_O_R15_none` | ours, PRs 176 and 175 | none, 0.05 µHa | factor of job 2 | the entries' errors are ten times the room |

## 4. Taken

- 10 atoms, free space, 1.0 to 3.6 bohr (10 cells): team scidis, open PRs 186 to 195. Our thread's claim `X-hchain-free-space` still covers them; its training is paused.
- 30 atoms, free space, 1.4 to 2.8 bohr (6 cells): ours, open PRs 319 to 324, not measured yet. The verifier's mixing value was 1.037 to 1.047 in short runs, close to the limit of 1.05.
- 4 to 10 atoms at 10 and 15 bohr (8 cells): ours, open PRs 170 to 176 and 235. Check runs claimed (`Q-04-hchain-small-3d14-rs20`, paused).
- Squares at 2.4 and 1.0 bohr: team scidis, open PRs 184 and 185.
- `chain_16_O_R1.51178_sto3g` and `chain_20_O_R3.6_sto6g`: team scidis, open PRs 196 and 58.
- 22 atoms in STO-6G (4 cells): ours, PR 89, passed.
- All cells above 128 orbitals: the verifier change is claimed (`X-verifier-large-basis`, active), the cells themselves are not.

## 5. Corrections

1. **122 should be 112.** The status of the hydrogen thread and its draft request to QMBL (`/mnt/project-files/hydrogen-large-basis/qmbl-issue-draft.md`) say 122 open rows have more than 128 orbitals. That counts all rows in the cc-pV and aug-cc-pV sets, including ten with 10 atoms in cc-pVDZ, which have 50 orbitals. The 78 mean-field rows are right. Fix it before the request is posted.
2. `targets.csv` (19:01 UTC) shows the listed values as best for the ten 10-atom cells and the square at 1.0 bohr. The open PRs 185 to 195 are lower.
3. `targets.csv` leaves out our own lower energies for eight 50-atom cells and for 30 atoms at 1.2, 3.2 and 3.6 bohr (table in job 3).
4. `targets.csv` sets the target of 4 atoms at 15 bohr equal to our own entry, -0.50000055(47). The van der Waals series gives about -0.50000047, so the entry lies low by noise and nothing can be gained there. The same holds within errors for 6 atoms at 15 bohr.
5. The reading notes (fork PR 34) call PR 186 "ours". It belongs to team scidis.
6. The memory note `hydrogen-free-space.md` calls the six 30-atom entries pending. They are open as PRs 319 to 324. `UNTRIED.md` and `EXPERIMENTS.md` still say that 4 atoms at 10 bohr was left out. It is open as PR 235.
7. The nine finished matrix product states (job 1) are in no publishing batch and not on QMBL, and their state files give "not found". The index calls that claim done.
8. Two listed "HF" values at 10 atoms and 1.0 bohr (cc-pVQZ -0.41505, cc-pV5Z -0.4155) are rounded and lie below the true Hartree-Fock energies (-0.4150357 and -0.4154885). Not even the best determinant ties them.
9. The reading notes suggest looking for lower Hartree-Fock solutions, "starting with 30 and 50 atoms at 1.0 bohr". In cc-pVTZ and larger the verifier refuses those cells even for a determinant, because the overlap of the basis functions is nearly singular (stage `unscorable` in `targets.csv`).

## 6. Not checked, and sources

- **Not checked:** I ran no training, no sampling and no verifier. How long QMBL's GPU needs for job 1 is unknown. Commands were compared with the usage texts, not run. The state in job 2 was tested on fixed points only.
- **From project memory:** the state of the free-space work, the publishing steps and the origin of the target rules. The coefficients of the van der Waals series (6.499, 124.4, 3286) and the exact two-atom energy are from my own memory; the solve reproduces the first two.
- **Files:** `targets.csv` and `cells.csv` (record book), public pull requests as named, `research/hydrogen-free-space/README.md` and `results/`, logs in `/mnt/project-files/hydrogen-free-space/`, `hchain-mps/README.md`, claims and logs on `origin/research-index` (19:19 UTC), thread "Improve hydrogen chains and sheets" (19:36 UTC), verifier v1.14.3.
