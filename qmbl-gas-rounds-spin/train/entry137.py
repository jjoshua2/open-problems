"""python entry137.py RUNS OUT_ROOT COMMIT CORE_HOURS: entry folders for fcc cells with all spins alike (137 electrons), from RUNS (own_137_RS.json, starts_137_RS.log, fin/137_RS/).
The weights must be at qmbl-gas-rounds-spin/states/INSTANCE/params.npz in COMMIT. PLAIN and RIVALS below are the simpler entries and listed values of the same rows.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import glob
import hashlib
import json
import os
import re
import sys

import numpy as np

runs, root, commit, hours = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
here = os.path.dirname(os.path.abspath(__file__))
fork = 'https://github.com/jjoshua2/open-problems'
up = 'https://github.com/quantum-many-body-leaderboard/open-problems/pull/'
date = '2026-12-30'
PLAIN = {30: (-22518.57, 0.21, 262), 40: (-17575.04, 0.17, 263), 50: (-14429.69, 0.13, 264), 60: (-12251.51, 0.12, 265), 70: (-10652.73, 0.10, 266), 80: (-9428.19, 0.09, 267), 100: (-7674.16, 0.08, 268)}
LISTED = {30: -22480.3, 40: -17536.8, 50: -14375.4, 60: -12223.3, 70: -10611.9, 80: -9404.3, 100: -7653.0}
table = []
for rs in PLAIN:
    name = f'fcc_137_P_137_0_{rs}'
    files = sorted(glob.glob(f'{runs}/own_137_{rs}*.json'))
    stats = f'{runs}/starts_137_{rs}.log'
    if not files or not os.path.exists(stats) or not os.path.exists(f'{runs}/fin/137_{rs}/logpsi.log'):
        print(rs, 'not complete'); continue
    data = [json.load(open(f)) for f in files]
    w = np.array([d['samples'] for d in data], float)
    e, s = np.array([d['energy'] for d in data]), np.array([d['error'] for d in data])
    E, S = (w * e).sum() / w.sum(), np.sqrt(((w * s) ** 2).sum()) / w.sum()
    chi = float((((e - E) / s) ** 2).sum()) / max(len(e) - 1, 1)
    S *= max(1.0, chi**0.5)
    check = open(f'{runs}/fin/137_{rs}/logpsi.log').read().strip(); assert '"pass": true' in check
    last = open(stats).read().strip().split('\n')[-1]
    moves, stuck = map(int, re.match(r'after (\d+) moves: far below ordinary log psi (\d+)', last).groups())
    over = float(re.search(r'highest log psi seen (-?[\d.]+) above', last).group(1))
    raw = open(f'{runs}/fin/137_{rs}/params.npz', 'rb').read(); sha = hashlib.sha256(raw).hexdigest()
    count = re.search(r'(\d+) trained numbers', open(f'{runs}/fin/137_{rs}/final.log').read()).group(1)
    p0, s0, pr = PLAIN[rs]
    gain, sg = p0 - E, np.hypot(S, s0)
    table.append((rs, E, S, chi, gain, gain / sg, LISTED[rs] - E, stuck, over, sha))
    out = f'{root}/submissions/HEG3D/{name}/{date}_jjoshua2_rounds-polarized'; os.makedirs(out, exist_ok=True)
    rows = '\n'.join(f"| {d['samples']:,} | {('uniform random positions, %s plain moves until all were near ordinary log psi, then %d along the drift' % (format(d['plain'], ','), d['burn'])) if d['random'] else 'walkers kept from the training, %d moves along the drift' % d['burn']} | {d['energy']:.2f} ± {d['error']:.2f} | {d['first_half']:.2f} and {d['second_half']:.2f} |" for d in data)
    train = 'To this were added the changes that training had made on 181 electrons at the same density, and then came 10 training steps on this cell.'
    began = 72 if rs == 30 else 128  # the shorter test at rs 30
    clusters = f'{began} chains began with a tight cluster of 4 to 137 electrons, squeezed to between 0.6 and 0.12 of its distances. After {moves:,} plain moves ' + ('all of them were back among ordinary configurations' if not stuck else f'{began - stuck} were back among ordinary configurations, and {stuck} clusters still held together at a far lower log psi') + (', and no chain ever had a log psi above the largest ordinary one.' if over <= 0 else f'. The highest log psi on the way was {over:.1f} above the largest of 1,024 ordinary configurations.')
    if os.path.exists(f'{runs}/knots_137_{rs}.json'):
        k = json.load(open(f'{runs}/knots_137_{rs}.json'))
        clusters += f" The clusters that hold together carry no weight. In a further test of {k['walkers']} clusters of 13 to 64 electrons, {k['held']} held out, and after moves that only go uphill the highest of them was still {-k['best']:.0f} below the average log psi of ordinary configurations, whose spread is {k['spread']:.0f}." + (' One more had come apart and was still on its way up.' if k.get('loose') else '')
    else: assert not stuck
    dropped = ''
    older = ''
    spread = '' if chi <= 1 else f' The runs differ by more than their error bars, so the combined error is widened by a factor of {chi**0.5:.2f}.'
    open(out + '/README.md', 'w').write(f"""# Electrons that move in rounds, all spins alike, on HEG3D/{name}

Prepared by an AI system (Claude in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy {E:.2f} ± {S:.2f}, from our own sampling, not from the verifier. The listed variational value is {LISTED[rs]:.1f}, so this is {LISTED[rs] - E:.0f} lower. Our simpler state on this cell, [#{pr}]({up}{pr}), has {p0:.2f} ± {s0:.2f} from full accelerated runs. This one is {gain:.1f} lower. It is a separate entry, and #{pr} stays open.

**State.** exp(U) times one determinant of plane waves, at moved coordinates. {count} trained numbers.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours (scalars, vectors and tensors). Products of the sums enter U, and the electron moves along the vectors among them.
- Pair functions of all distances with the exact cusp.
- Waves of the charge density over the whole cell, in U and in the first move.

It is the form of our state on 181 electrons with all spins alike, and of our entries on 136 electrons ([#465]({up}465) to [#470]({up}470)) without the parts that need opposite spins.

**Where it comes from.** The start is the state of #{pr}, written in the numbers of the new form. {train} The steps are Newton steps on the energy with the measured curvature, with 1,024 walkers, on a CPU. Numbers that only rare places feel are held small.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `train/` holds the compiled engine and the training. Code and checkpoint are Apache-2.0.

## Measurement

| samples | start and burn-in | energy | halves of the run |
|---:|---|---:|---|
{rows}

{'`energy_per_site` is their average, weighted by samples. ' if len(data) > 1 else ''}The numbers of the state were fixed before, all samples count, and none is clipped. {'The runs have' if len(data) > 1 else 'The run has'} {' and '.join(str(d['walkers']) for d in data)} chains, and {'each' if len(data) > 1 else 'its'} error bar comes from the spread of the chain means.{spread}{dropped} The raw output is in `log.txt`.

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations against the compiled engine.
- The engine is built with strict floating-point rules. At 181 electrons and rs 50, and at 136 electrons and rs 30, its log psi and gradient agree with automatic differentiation of the JAX version to 1e-10 (`train/test_fcc_precision.py`).{older}
- Crowded starts: {clusters}

## AI involvement

Claude in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
""")
    lines = ['Prepared by an AI system (Claude in Claude Code), not checked by a person.', '', '== own measurement (train/own.py), microhartree per electron ==', *map(json.dumps, data), '', '== op_verify.py logpsi-check ==', check, '', '== crowded starts (train/starts.py) ==', open(stats).read().strip()]
    if os.path.exists(f'{runs}/knots_137_{rs}.json'): lines += ['', '== tight clusters, then moves uphill only (train/knots.py) ==', json.dumps(k)]
    open(out + '/log.txt', 'w').write('\n'.join(lines) + '\n')
    open(out + '/metadata.yaml', 'w').write(f"""system: "Electrons moving in rounds, all spins alike (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude"
harness: "Claude Code"
instance: "HEG3D/{name}"
energy_per_site: {E * 1e-6:.8f}
sigma_per_site: {S * 1e-6:.8f}
sigma_method: "chains"
samples: {int(w.sum())}
state:
  framework: "jax"
  entry_point: "qmbl-gas-rounds-spin/state.py:build"
  build: null
  kernel: null
  adapter: null
  code_url: "{fork}/tree/{commit}"
  checkpoint_url: "{fork}/raw/{commit}/qmbl-gas-rounds-spin/states/{name}/params.npz"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hours}
  notes: "Rough estimate of training and our own measurement."
paper: null
date: "{date}"
""")
print('| rs | energy | plain entry | lower by | combined SE | below listed | runs chi2 | far below after | log psi over | SHA-256 |\n|---|---|---|---|---|---|---|---|---|---|')
for r in table: print('| %d | %.2f ± %.2f | #%d | %.1f | %.0f | %.1f | %.2f | %d | %.1f | %s |' % (r[0], r[1], r[2], PLAIN[r[0]][2], r[4], r[5], r[6], r[3], r[7], r[8], r[9]))
