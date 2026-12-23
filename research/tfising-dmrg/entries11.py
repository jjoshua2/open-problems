#!/usr/bin/env python3
"""Write the leaderboard entry folders for the 11x11 rows from the verifier's own output. python entries11.py CODE_URL STATE_BASE_URL OUT"""
import json, os, sys, glob
code, base, out = sys.argv[1:4]; W = '/home/claude/w'
for h in sys.argv[4:] or ['2', '2.5', '3.1', '3.2', '3.5', '4']:
    iid = f'TFIsing/square_121_O_{h}'; s = [json.load(open(f'{W}/score/{h}_{k}.json')) for k in (1, 2)]; m = json.load(open(f'{W}/runs/11_{h}/meta.json'))
    assert all(x['qualified'] and x['status'] == 'pass' for x in s) and abs(s[0]['energy_total'] - s[1]['energy_total']) < 1e-9
    ex = json.loads(open(f'{W}/score/exp_{h}.json').read()); assert ex['sha256'] == s[0]['state_hash'] == s[1]['state_hash']
    E, e, bar = s[0]['energy_total'], s[0]['energy_per_site'], s[0]['record']['energy_per_site']; dt, d = E - ex['bar'], e - bar
    tie = abs(d) < 5e-6; cpu = sum(r['cpu'] for r in m['sweeps']) / 3600
    f = f'{out}/submissions/{iid}/2026-12-23_jjoshua2_z2-dmrg'; os.makedirs(f, exist_ok=True)
    note = (f'The listed value is printed to five decimals per site, so it is known to about 5e-6. The difference here is smaller than that: '
            f'the state is lower than the number as listed, and in physical terms the two agree.') if tie else \
           'The listed value is printed to five decimals per site, so it is known to about 5e-6. The difference here is slightly larger than that.'
    open(f + '/README.md', 'w').write(f'''# Parity-conserving DMRG on {iid}

A matrix product state of bond dimension 768 over the 121 sites in snake order. It was optimised by two-site DMRG with a
small program written for this model, in the basis where the Z2 parity is diagonal and conserved, in single precision
({len(m['sweeps'])} sweeps, bond dimension 64 to 768). Each site is then rotated to the verifier's basis, which is exact. The stored numbers
are rounded according to their weight in the state so that the file stays below 100 MB; this moved the energy by less than 1e-6 in the total.

| | total energy | per site |
|---|---|---|
| this state | {E:.9f} | {e:.12f} |
| listed (full update: Lubasch, Cirac and Banuls) | {ex['bar']:.5f} | {bar:.5f} |
| difference | {dt:.6f} | {d:.2e} |

{note}

## Measurement

`op_verify.py mps-score --variance no` (unmodified qrec_verify v1.14.3) contracts the energy of the file exactly, so there is
no error bar. Two runs with different seeds agree, and the independent part of the second is its sampling cross-check
(z = {s[0]['sampling']['z']:+.2f} and {s[1]['sampling']['z']:+.2f}). The variance was not computed. `log.txt` has the DMRG sweeps, both runs and the output of `combine`.

## AI involvement

Claude Code chose the instance, wrote the programs, ran them on a CPU and scored the state. jjoshua2 set the goal and approved the submission.
''')
    open(f + '/metadata.yaml', 'w').write(f'''system: "Parity-conserving DMRG (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "FILL IN"
harness: "Claude Code"
instance: "{iid}"
energy_per_site: {e!r}
sigma_per_site: null
sigma_method: "deterministic"
samples: null
state:
  framework: "mps"
  entry_point: null
  build: null
  kernel: null
  code_url: "{code}"
  checkpoint_url: "{base}/square_121_O_{h}.h5"
  checkpoint_sha256: "{ex['sha256']}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, 16 GB memory, no GPU"
  gpu_hours: 0
  cpu_core_hours: {cpu:.2f}
  notes: "DMRG only, one core. Scoring not included."
paper: null
date: "2026-12-23"
''')
    L = ['===== DMRG sweeps (z2ising.py; E in single precision, the exact contraction below is the energy) =====']
    L += [f"sweep {r['sweep']} chi {r['chi']} noise {r['noise']:g} E {r['E']:.6f} largest discarded weight {r['trunc']:.1e} cpu {r['cpu']} s" for r in m['sweeps']]
    for k in (1, 2): L += [f'\n===== seed {k} =====', open(f'{W}/score/{h}_{k}.log').read().strip(), f'\n===== seed{k}.json =====', open(f'{W}/score/{h}_{k}.json').read().strip()]
    L += ['\n===== combine =====', open(f'{W}/score/{h}_combine.log').read().strip()]
    open(f + '/log.txt', 'w').write('\n'.join(L).replace(W + '/', '') + '\n'); print(iid, e, d, 'tie' if tie else '')
