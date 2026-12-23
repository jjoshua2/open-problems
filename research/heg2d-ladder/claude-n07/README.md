# 114 electrons on the 2D square: layer strength and refit (index item N-07)

States of [PR 158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) (rs 50) and [PR 97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) (rs 5). CPU only.

| File | What it does |
|---|---|
| `refit-114b50/`, `refit-114b5/` | the refitted states in entry form: `state.py` (JAX) and `params.npz` |
| `state_refit.py` | the same code, with the layer strengths as parameters. With the old numbers it reproduces both entries to 1e-8 |
| `layer.cpp`, `measure.inc`, `screen.inc`, `eg.py`, `build.sh` | C++ kernels with a Python wrapper: log psi, sampler, local energy split by term. `bash build.sh` needs `pip install scipy-openblas64` |
| `sample.py` | resumable sampler. Example: `python3 sample.py out 50 3.5 1 64 160 .1 12`, or with a coefficient file at the end and 0 as the layer value |
| `ana.py` | compares layer values on stored samples |
| `fit4.py` | linear method over the pair, shell, layer, three-electron and backflow coefficients, chosen on held-out walkers |
| `finals.py` | final energies, split R-hat, autocorrelation, agreement of the two kinetic forms |
| `screen.py` | the verifier's 20 compression maps |
| `startcoef.py`, `entry-params/` | coefficient file of a packaged state, and the two original parameter files |
| `parity.py`, `t9.py`, `verifier_pieces.py` | checks against the packaged entries, the JAX state, finite differences, and the verifier's own Ewald sum, kinetic energy and symmetry gates |
| `c50_*.npz`, `c5_*.npz` | coefficients after each round. `c50_4` and `c5_5` are the final ones |

**Sampling.** The chain moves in the coordinates before the eight-step map, with weight psi^2 times the map's Jacobian. Proposals are Hamiltonian trajectories guided by the gradient of a cheaper surrogate. The accept step uses the exact weight. All layer strengths share the same samples, because they don't move the nodes.

**Three-electron term.** For six Gaussian widths and for same and opposite spin, V_i is the sum over neighbours of the weighted separation, in units of rs. U = V / sqrt(1 + |V|^2/4) keeps each vector bounded, and the log amplitude gets the sum over i of all 78 products U^c . U^d. The displacement cost of the old layer is set to zero, because the fit wanted a negative one, which isn't safe under compression.

## Refit another entry

Works for entries with **as many electrons up as down, closed shells, zero twist, square cell and the eight-step layer once**, at any density. Checked on #152 (90 electrons, rs 30): log psi equals the entry to 2e-7, and one short round predicts about 35 uHa per electron lower on held-out chains (not yet confirmed by fresh samples).

```bash
bash build.sh
export N07_N=90 N07_PARAMS=/path/to/entry/params.npz        # not needed for 114 electrons at rs 50 and 5
P=2.5                                                       # the number typed into the entry's state.py, check it there
python3 parity.py 30 /path/to/entry/state.py $P             # must agree to about 1e-6, or stop here
python3 startcoef.py 30 $P r0.npz
python3 sample.py runs/r0 30 0 2 64 100 .1 12 r0.npz        # 6,400 samples, resumable
python3 fit4.py 30 r1.npz r0.npz .35 runs/r0                # repeat sample and fit with r1, r2, ... and a new seed each time
ETA=0 python3 sample.py runs/fa 30 0 101 64 320 .1 12 rN.npz   # final: two new seeds, one odd (uniform start), one even (grid)
ETA=0 python3 sample.py runs/fb 30 0 102 64 320 .1 12 rN.npz
python3 finals.py 30 rN.npz runs/fa runs/fb
python3 screen.py 30 rN.npz runs/fa                         # all 20 maps must pass
python3 -c "import eg,numpy as np;g=eg.load(30);g.layer(1.5);z=np.load('rN.npz');eg.export(g,z['c'],z['eta'],'params.npz')"
```

The entry is then `state_refit.py` as `state.py`, plus `params.npz`. `VERIFIER=/path/to/verifier python3 verifier_pieces.py 30 ENTRY_DIR rN.npz runs/fa` compares it with the verifier's own energy code.

**What to know before starting**

- Step size: .1 (rs 30 to 50) and .08 (rs 5), in units of rs. Aim for 65 to 85 percent acceptance. Sample arguments are: folder, rs, layer value (0 when a coefficient file follows), seed, chains, blocks, step, steps per trajectory, file.
- Expect 3 to 5 rounds. Stop when the held-out gain is within about 2 standard errors of zero, or under 2 uHa.
- **Judge by fresh samples only.** A held-out gain is reweighted.
- `fit4.py` keeps the displacement cost at the old value or at zero, never negative, and limits weakly determined three-electron strengths. Leave both in: they protect against collapse.
- The final numbers of one cell are a poor start for another density. Start from the entry's own parameters.
- Each cell needs its own process, because the number of electrons is fixed when the library starts.

**Not supported yet:** polarized cells (they use another contact term and wavelength profile, one spin only), the layer applied twice (#98), the `w` term of the base state when it isn't zero, 3D.
