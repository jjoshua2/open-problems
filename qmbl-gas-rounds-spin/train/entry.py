"""python entry.py INSTANCE FOLDER COMMIT OUT_ROOT CORE_HOURS: the leaderboard entry of one liquid, from FOLDER (own*.json, logpsi.log, score*.json/.log if there are any).
The weights must be at qmbl-gas-rounds-spin/states/INSTANCE/params.npz in COMMIT. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import glob
import hashlib
import json
import os
import sys

import numpy as np

name, folder, commit, root, hours = sys.argv[1:6]
here = os.path.dirname(os.path.abspath(__file__))
fork = 'https://github.com/jjoshua2/open-problems'
rel = f'qmbl-gas-rounds-spin/states/{name}/params.npz'
date = os.environ.get('DATE', '2026-12-24')
raw = open(f'{here}/../../{rel}', 'rb').read()
kind, N, _, up, down, rs = name.split('_')
rows = json.load(open(f'{os.environ.get("PROBLEMS", "/home/user/qmbl/data")}/HEG3D/{name}.json'))['rows']
listed = min(r['energy'] for r in rows if r['bound_type'] == 'variational') / int(N) * 1e6
runs = [json.load(open(f)) for f in sorted(glob.glob(f'{folder}/own*.json'))]
w = np.array([r['samples'] for r in runs], float)
E = (w * [r['energy'] for r in runs]).sum() / w.sum()
S = np.sqrt(((w * [r['error'] for r in runs]) ** 2).sum()) / w.sum()
n = int(w.sum())
scores = [(json.load(open(f)), open(f[:-5] + '.log').read()) for f in sorted(glob.glob(f'{folder}/score*.json'))]
check = open(f'{folder}/logpsi.log').read().strip()
text = {
    True: "**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. `logpsi-check` passes. We ran the verifier's sampler and gates on the same kind of state at another density: " + os.environ.get('OTHERS', ''),
    False: "The verifier's own `evaluate()` (its sampler, gates and statistics) was run on our CPU with log psi and local energies from the compiled engine, both compared with `state.py` and the verifier's own Laplacian on samples of the run (`train/score.py`). The number of samples is below the default of 65,536, all other settings are the default ones:\n\n| seed | samples | energy | status | gates that did not pass outright |\n|---|---|---|---|---|\n"
    + '\n'.join(f"| {s['seed']} | {s['n_samples']:,} | {s['energy_per_site'] * 1e6:.1f} ± {s['sigma_per_site'] * 1e6:.1f} | {s['status']} | {'; '.join(g['name'] + ' ' + g['status'] for g in s['gates'] if g['status'] != 'pass') or 'none'} |" for s, _ in scores)
    + "\n\nThe gate `kinetic_paths` was run on the compiled engine too (its Laplacian against finite differences of its psi with the verifier's step), and the verifier's own Laplacian on two samples, to save time and memory." + os.environ.get('NOTE', ''),
}[not scores]
out = f'{root}/submissions/HEG3D/{name}/{date}_jjoshua2_rounds-spin-waves'
os.makedirs(out, exist_ok=True)
open(out + '/README.md', 'w').write(f"""# Electrons that move in rounds, with waves of the spin density, on HEG3D/{name}

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy {E:.1f} ± {S:.1f}, from our own sampling. The listed variational value is {listed:.1f}.

**State.** exp(U) times one determinant of plane waves for each spin, taken at moved coordinates. About 1,780 numbers, the same count at any number of electrons.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours (scalars, vectors and tensors, separate for equal and opposite spins). Products of the sums enter U, and the electron moves along the vectors by amounts that depend on its own sums and those of its partners.
- Pair functions of all distances with the exact cusps.
- Waves of the charge density and of the spin density over the whole cell, in U and in the first move, with a weight for charge times charge, charge times spin and spin times spin. With {up} up and {down} down electrons the two densities are coupled.
- Pairs of electrons of opposite spin are lifted from occupied to empty waves, with one law of 12 numbers for the amplitude.

**Where it comes from.** The first weights are those of the Slater-Jastrow-backflow states with three-body terms of the same fork (branch `claude-q15-fcc-20261223`), written in the numbers of this state. Everything beyond was trained at 136 electrons at rs 80 and carried from density to density, with training at each.

**Training.** Newton steps on the energy with the measured curvature (`train/train.py`), on a CPU. Numbers that only rare places feel are held small; without that they run away and samples end in false pockets.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `qmbl-gas-rounds-spin/train/` holds the compiled engine and the training. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from {n:,} samples of our own sampler (`train/own.py`), with the numbers fixed and fresh seeds. All samples count, none is clipped. The error bar comes from the spread of the chain means. The raw output is in `log.txt`.

{text}

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations, against the compiled engine.
- Derivatives, gradient and Laplacian of the engine match automatic differentiation of the JAX version to 11 digits in small cells (`train/test_engine.py`).

## AI involvement

Claude Opus 5.6 in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
""")
lines = ['Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.', '', '== own measurement (train/own.py), microhartree per electron ==', *map(json.dumps, runs), '', '== op_verify.py logpsi-check ==', check]
for s, log in scores:
    lines += ['', f"== the verifier's evaluate(), seed {s['seed']} ==", log.strip()]
open(out + '/log.txt', 'w').write('\n'.join(lines) + '\n')
open(out + '/metadata.yaml', 'w').write(f"""system: "Electrons moving in rounds with spin-density waves (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude Opus 5.6"
harness: "Claude Code"
instance: "HEG3D/{name}"
energy_per_site: {E * 1e-6:.8f}
sigma_per_site: {S * 1e-6:.8f}
sigma_method: "chains"
samples: {n}
state:
  framework: "jax"
  entry_point: "qmbl-gas-rounds-spin/state.py:build"
  build: null
  kernel: null
  adapter: null
  code_url: "{fork}/tree/{commit}"
  checkpoint_url: "{fork}/raw/{commit}/{rel}"
  checkpoint_sha256: "{hashlib.sha256(raw).hexdigest()}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hours}
  notes: "Rough estimate of training and our own measurement. Verifier runs, tests and discarded runs are not counted."
paper: null
date: "{date}"
""")
print(out, f'{E:.1f} +- {S:.1f}', 'below listed by', f'{listed - E:.0f}')
