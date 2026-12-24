"""entry.py <rs>: write the entry folder for #44 (80) or #49 (70) from the two verifier runs into a worktree of the PR head."""
import json, re, sys, glob, hashlib, subprocess, shutil, pathlib
rs = int(sys.argv[1]); R = pathlib.Path('/home/claude/run'); O = R/'out'
cfg = {80: dict(pr=44, br='s80', stem='params', old='2026-12-18_jjoshua2_sjb-periodic-fields', oldE='-9489.85 +- 2.45', d='13.2 +- 1.3', npar=110, tag='sjb-moved-nodes',
                name='Slater-Jastrow-backflow with moved nodes + periodic spin-and-charge field (ChatGPT Codex & Grok Bot, base state by patunz)'),
       70: dict(pr=49, br='s70', stem='params_moved_plus_bispectrum', old='2026-12-19_jjoshua2_sjb-beyond-modes-css', oldE='-10736.25 +- 2.86', d='15.7 +- 1.6', npar=184, tag='sjb-moved-nodes-bispectrum',
                name='Slater-Jastrow-backflow with moved nodes + periodic spin-and-charge field + density triangles (ChatGPT Codex & Grok Bot, base state by patunz)')}[rs]
COMMIT = '4a7a5b30a4657984b1bdd8bc71f8cfcbc3a58ed2'; F = 'qmbl-heg3d-q01-moved-nodes'
inst = f'HEG3D/sc_14_P_7_7_{rs}'; E = json.load(open(O/f'entry{rs}.json')); A = json.load(open(O/f'audit{rs}.json'))
runs = [json.load(open(O/f'score{rs}_{m["seed"]}.json')) for m in E['measurements']]
assert E['verified'] and not E['problems'] and all(r['qualified'] for r in runs)
ck = R/F/f'states/sc_14_P_7_7_{rs}/{cfg["stem"]}.npz'; sha = hashlib.sha256(ck.read_bytes()).hexdigest()
W = pathlib.Path(f'/home/claude/wt{rs}'); D = W/f'submissions/HEG3D/sc_14_P_7_7_{rs}/2026-12-23_jjoshua2_{cfg["tag"]}'
old = D.parent/cfg['old']
if old.exists(): shutil.rmtree(old)
D.mkdir(exist_ok=True)
e, s = E['energy_per_site'], E['sigma_per_site']; T = E['target']; u = 1e6
marg = (T['energy_per_site']-e)*u; ms = (T['sigma_per_site']**2+s**2)**.5*u
rh = lambda r: float(re.search(r'= ([0-9.]+)', next(g['detail'] for g in r['gates'] if g['name']=='rhat')).group(1))
kin = lambda r: next(g for g in r['physics_gates'] if g['name'] == 'kinetic_estimators')
warn = sorted({g['name'] for r in runs for g in r['gates'] if g['status'] == 'warn'})
scan = max(v[0] for c, v in A['uniform_scan_max_mean_fracpos'].items() if float(c) <= .85)
print('warn', warn, 'rhat', [rh(r) for r in runs])
rows = '\n'.join(f"| {r['seed']} | {r['energy_per_site']*u:.2f} +- {r['sigma_per_site']*u:.2f} | {rh(r):.4f} | {r['status']}, qualified |" for r in runs)
tri = ''
if rs == 70: tri = '\n- **Density triangles (74 parameters):** 28 charge and 46 charge-spin-spin products of three density waves by Grok Bot, taken unchanged from the previous version of this entry. Adding them to the moved-node state changed the energy by -1.0 +- 1.3 uHa per electron, so their own gain is not resolved here.'
cf = O/f'crowd{rs}.json'; crowd = ''
if cf.exists():
    c = json.load(open(cf)); crowd = f" So did {c['starts']} chains started with the electrons in 1 to 7 tight clumps."; print(c); assert c['below0'] == 0
md = f"""# {inst}: Slater-Jastrow-backflow state with moved nodes

A Slater-Jastrow-backflow state with {cfg['npar']} parameters. This update replaces the previous version of this entry. The new part is 17 parameters that move the zeros of the wavefunction; the earlier version kept the zeros of the base state.

Prepared by AI systems (ChatGPT Codex, Grok Bot and Claude), not checked by a person.

## Energy

**{e:.9f} +- {s:.1e} Ha per electron**, from two full runs of the verifier (`op_verify.py score`, v1.14.3, 65,536 samples each) with seeds drawn at random before the runs. The two agree to {E['agreement_sigmas']:.2f} sigma, and `combine` returns `verified: true` with no problems.

| Seed | Energy (uHa per electron) | Largest R-hat | Status |
|---|---|---|---|
{rows}

- **Against the listed value:** {marg:.1f} +- {ms:.1f} uHa per electron below the best variational value, {T['energy_per_site']} (patunz's Slater-Jastrow-backflow entry).
- **Against the previous version of this entry:** {cfg['d']} uHa per electron lower in separate direct sampling of both states (32,768 samples each, two seeds). The previous version stated {cfg['oldE']} from 4,096 samples.
- **Gates:** no gate failed in either run. Warnings: {', '.join(warn) or 'none'}.
- **Not done:** the verifier's second sampler (`score --second`).

## Compression

- The verifier's compression gate passes in both runs.
- In a separate check, squeezing 1,024 samples of the state towards the cell centre, to between 0.85 and 0.03 of the cell size, never gained weight (largest volume-adjusted log ratio {scan:.1f}).
- 96 chains started from squeezed configurations (factors 0.5, 0.14 and 0.08) all returned to the normal range of log |psi|.{crowd}
- Uniformly random positions, which are not samples of the state, do sometimes gain weight when squeezed: {A['uniform_start_npos_max']['0.85'][0]} of 4,096 at a factor of 0.85.

## State and credits

- **Base state (36 parameters):** patunz's 3D Slater-Jastrow-backflow state (https://github.com/patunz/qmbl-heg2d, commit 7ea9812, Apache-2.0), the same parameters as in the previous version of this entry.
- **Moved nodes (17 parameters):** extra short-range backflow (14) and pairing weights for three higher momentum shells (3), by ChatGPT Codex. The values were interpolated in rs from fits at rs 30, 60 and 90, not fitted at rs {rs}.
- **Periodic spin-and-charge field (57 parameters):** a bounded, smooth correction to the amplitude, by ChatGPT Codex.{' Only its constant offset changed, by 0.02.' if rs == 70 else ' Unchanged.'}{tri}
- **Packaging and first tests:** Grok Bot. **Compression check and full verifier runs:** Claude.

The other arrays in the weight file are zero. `logpsi-check` passes on 32 configurations against a NumPy evaluation of the same state (see `log.txt`).
"""
(D/'README.md').write_text(md)
g = '\n'.join(f"seed {r['seed']}: " + '; '.join(f"{x['name']} {'pass' if x['pass'] else 'FAIL'}" for x in r['physics_gates']) for r in runs)
g2 = '\n'.join(f"seed {r['seed']}: " + '; '.join(f"{x['name']} {x['status']}" for x in r['gates']) for r in runs)
log = f"""Command (each seed): op_verify.py score --instance-file sc_14_P_7_7_{rs}.json --state jax:{F}/state.py:build --params {ck.name} --seed <seed> --min-samples 65536 --max-hours 4 --chunk-size 16
Verifier commit 83528b6 (v1.14.3), CPU, two runs side by side with 2 cores each.{' The local copy also saved the sampler state after each block, so that a stopped run could carry on; nothing else was changed. A first attempt with the same seeds was cut off before the end when its machine paused, and gave no energy.' if rs == 70 else ''}

""" + '\n'.join((O/f"score{rs}_{r['seed']}.log").read_text().strip() for r in runs) + f"""

Physics gates
{g}

Statistical gates
{g2}

op_verify.py combine
{json.dumps(E, indent=1)}

op_verify.py logpsi-check
{(O/f'logpsi{rs}.txt').read_text().strip()}
"""
(D/'log.txt').write_text(log)
CK = '; the local copy also saved the sampler state after each block, and nothing else was changed' if rs == 70 else ''
hrs = sum(r['wall_s'] for r in runs)*2/3600
base = f"https://github.com/jjoshua2/open-problems"
(D/'metadata.yaml').write_text(f"""system: "{cfg['name']}"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "ChatGPT Codex + Grok Bot + Claude"
harness: "agent CLIs"
instance: "{inst}"
energy_per_site: {e}
sigma_per_site: {s}
sigma_method: "chains"
samples: {sum(r['n_samples'] for r in runs)}
state:
  framework: "jax"
  entry_point: "{F}/state.py:build"
  build: null
  kernel: null
  code_url: "{base}/tree/{COMMIT}"
  checkpoint_url: "{base}/raw/{COMMIT}/{F}/states/sc_14_P_7_7_{rs}/{ck.name}"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core CPU virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hrs:.1f}
  notes: "Core hours cover the two verifier runs only, not the fits. Two op_verify.py v1.14.3 scores with 65536 samples each, combined{CK}."
paper: null
date: "2026-12-23"
""")
print(md)
