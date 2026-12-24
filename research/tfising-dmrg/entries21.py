#!/usr/bin/env python3
"""Write the leaderboard entry folders for the sampled 21x21 states from the measurement files. python entries21.py CODE_URL BASE_URL OUT DATE h [h ...]"""
import json, os, re, sys, hashlib, numpy as np
code, base, out, date = sys.argv[1:5]; W = '/home/claude/w'
for h in sys.argv[5:]:
    iid = f'TFIsing/square_441_O_{h}'; P = f'{W}/states21/square_441_O_{h}.npz'; m = [json.load(open(f'{W}/meas/{h}_{s}.json')) for s in (1, 2)]; inst = json.load(open(f'{W}/qmbl/data/TFIsing/square_441_O_{h}.json'))
    w = [1 / x['sigma'] ** 2 for x in m]; E = sum(a * x['E'] for a, x in zip(w, m)) / sum(w); sg = (1 / sum(w) + 5e-5 ** 2) ** .5; bar = min(r['energy'] for r in inst['rows'] if r.get('bound_type') == 'variational'); N = 441
    z = np.load(P); npar = sum(z[k].size for k in ('J', 'W', 'B', 'b', 'c', 'a', 'm', 'd')); e, se, d = E / N, sg / N, (E - bar) / N; log = open(f'{W}/runs/w21_{h}.log').read(); hrs = float(re.findall(r'300 E .* t (\d+) ', log)[-1]) * 4 / 3600
    f = f'{out}/submissions/{iid}/{date}_jjoshua2_jastrow-filter'; os.makedirs(f, exist_ok=True)
    note = 'The listed value is printed to five decimals per site. ' + ('The difference is larger than that rounding.' if abs(d) > 5e-6 else 'The difference is smaller than that rounding, so in physical terms the two agree.')
    open(f + '/README.md', 'w').write(f'''# Jastrow state with learned filters on {iid}

A positive state in the basis of the coupling, with s = +1 or -1 on the 441 sites:

    log psi(s) = 1/2 s.J.s + sum_R [ a.u_R + c.tanh(B u_R + b_R) ] + log 2cosh( m.s + sum_R d.tanh(t_R) )

t_R are 16 linear filters of the 7x7 spins around site R (cut off at the edges) and u_R = log cosh(t_R). J, b and m share the symmetry of the
square, and couplings beyond a distance of 2.9 depend on the displacement only. The file holds {npar} numbers, of which 3121 are independent.
The first part is even under a global flip and the last one lets the state describe both magnetised sectors at once.

It was optimised by stochastic reconfiguration with 4096 samples a step, starting from a smaller lattice and then from neighbouring fields. The last
stage took 300 steps with a damping of 1e-6 of the mean diagonal, solved in double precision. That small damping is what mattered most: on 11x11 it
lowered the variance about twentyfold against 1e-3, at the same number of parameters.

| | per site |
|---|---|
| this state | {e:.7f} +- {se:.1e} |
| listed (full update: Lubasch, Cirac and Banuls) | {bar / N:.5f} |
| difference | {d:.1e} |

{note}

## Measurement

Our own sampling, not the official verifier: two runs with different seeds, each with 1024 chains from random spins, 512 sweeps of single flips to forget the start,
then {m[0]['n']} samples two sweeps apart. The runs give {m[0]['E']:.5f} +- {m[0]['sigma']:.5f} and {m[1]['E']:.5f} +- {m[1]['sigma']:.5f} in the total, with split R-hat
{m[0]['rhat']:.4f} and {m[1]['rhat']:.4f}. The error bar comes from the spread of the chain means, plus 5e-5 in the total for
single-precision rounding in our kernels, added in quadrature. The energy variance is {m[0]['var']:.4f} in the total. Against the verifier's operator and
local-energy code in double precision, on 48 samples of each run, single local energies differ by up to {max(x['verifier_eloc_max_difference'] for x in m):.0e} and their mean by up to {max(abs(x['verifier_eloc_mean_difference']) for x in m):.0e} in the total. We did not run `op_verify.py score` at this size, because its sampler needs about 8e9 evaluations of
log psi and we only had four CPU cores. The same code on the open 4x4 lattice passes every gate of it. `log.txt` has the training log, both measurements and `logpsi-check`.

## AI involvement

Claude Code chose the instance, wrote the programs, ran them on a CPU and measured the state. jjoshua2 set the goal and approved the submission.
''')
    open(f + '/metadata.yaml', 'w').write(f'''system: "Jastrow with learned filters (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "FILL IN"
harness: "Claude Code"
instance: "{iid}"
energy_per_site: {e:.9f}
sigma_per_site: {se:.2e}
sigma_method: "chains"
samples: {sum(x['n'] for x in m)}
state:
  framework: "jax"
  entry_point: "research/tfising-dmrg/state.py:build"
  build: null
  kernel: null
  code_url: "{code}"
  checkpoint_url: "{base}/square_441_O_{h}.npz"
  checkpoint_sha256: "{hashlib.sha256(open(P, 'rb').read()).hexdigest()}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, 16 GB memory, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hrs:.1f}
  notes: "Last training stage only. Earlier stages at neighbouring fields took a similar time."
paper: null
date: "{date}"
''')
    L = ['===== last training stage (vmcc.py) =====', log.strip()]
    for s in (1, 2): L += [f'\n===== measure.py, seed {s} =====', json.dumps(m[s - 1], indent=1)]
    L += ['\n===== op_verify.py logpsi-check =====', open(f'{W}/meas/{h}_logpsi.log').read().strip()]
    open(f + '/log.txt', 'w').write('\n'.join(L).replace(W + '/', '') + '\n'); print(iid, f'{e:.8f} {se:.1e} diff {d:.2e} z {(E - bar) / sg:.1f}')
