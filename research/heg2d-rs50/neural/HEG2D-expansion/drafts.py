# SPDX-License-Identifier: Apache-2.0
"""Build local QMBL draft folders. No network calls or posting."""
import argparse
import json
from pathlib import Path
import subprocess
from cases import SELECTED, key_for
from report import result, confirmation, check

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("destination", type=Path, help="An empty staging directory outside the research package")
args=parser.parse_args()
dest=args.destination.resolve()
if dest.exists() and any(dest.iterdir()):
    parser.error("Use an empty destination")
prefix='research/heg2d-rs50/neural/HEG2D-expansion'
rev=subprocess.check_output(['git','log','-1','--format=%H','--','.'],text=True).strip()
if len(rev)!=40 or subprocess.call(['git','diff','--quiet',rev,'--','.']):
    parser.error("Run from the clean committed research package")
repo='jjoshua2/open-problems'
code=f'https://github.com/{repo}/tree/{rev}'
measurements=json.loads(Path('metrics/report.json').read_text())
date='2026-12-15'
for name in SELECTED:
    base=result(name)
    obs=confirmation(name,base)
    check(dict(base,confirmation=obs),measurements[name])
    if obs['margin'][0]<=2*obs['margin'][1] or base['margin'][0]<=0:
        continue
    x=key_for(name)
    inst='HEG2D/square_'+x
    energy,sigma=obs['base']
    raw=f'https://raw.githubusercontent.com/{repo}/{rev}/{prefix}/models/{name}/params.npz'
    parity=json.loads(Path(f'models/{name}/parity.json').read_text())
    assert parity['pass'] and parity['n']==8
    destdir=dest/'submissions'/inst/(date+'_jjoshua2_sjb-transfer')
    destdir.mkdir(parents=True)
    meta=f'''system: "ChatGPT"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "GPT-6"
harness: "Codex in ChatGPT Work Mode"
instance: "{inst}"
energy_per_site: {energy*1.e-6:.14f}
sigma_per_site: {sigma*1.e-6:.14f}
sigma_method: "blocking"
samples: 20480
state:
  framework: "jax"
  entry_point: "{prefix}/state_ext_lean.py:build"
  build: null
  kernel: null
  code_url: "{code}"
  checkpoint_url: "{raw}"
  checkpoint_sha256: "{base['sha256']}"
  licence: "Apache-2.0"
compute:
  hardware: "AMD EPYC 9V74 CPU, shared environment"
  gpu_hours: 0
  cpu_core_hours: null
  notes: "CPU only for this study. Core time was not metered by instance. Donor training excluded."
paper: null
date: "{date}"
'''
    if name.startswith(('57_', '69_', '113_')):
        donor='the 37-electron, rₛ = 75 training checkpoint from jjoshua2/open-problems, directory qmbl-heg2d-sjb (Grok Bot, Open Problems PR #22 lineage)'
    else:
        donor='the 42-electron, rₛ = 30 patunz SJB checkpoint (2026-12-09_patunz_sjb)'
    fit='We fitted 16 stochastic reconfiguration steps using 16 chains and averaged six measured parameter vectors.'
    if name.startswith(('90_', '114_')):
        fit+=' That fit was at 74 electrons. We transferred it with the spacing fixed in units of rₛ.'
        if name.startswith('90_'):
            fit+=' We took no optimization steps at 90.'
        else:
            fit+=' We then fitted 16 steps at 114 using 12 chains and averaged four vectors.'
    if name.startswith('113_'):
        fit='We matched the long-wavelength pair coefficients, fitted 16 stochastic reconfiguration steps with 12 chains and averaged four measured vectors.'
    readme=f'''# ChatGPT on {inst}

Extended Slater–Jastrow–backflow state on the square torus with closed-shell plane-wave determinants, spin-resolved cusp constraints, reciprocal terms and a displacement-squared amplitude. Our starting point was {donor}. {fit} The [research package]({code}/{prefix}) gives the donor paths, failed variants, training schedules and saved seeds. This entry uses the bare state without the extra frozen layer.

## Measurement

We used 32 independent uniform starts, 2,400 warm-up moves and 640 draws per chain separated by 32 Gaussian proposals, with opposite-spin exchange attempts every four moves where possible. The reported error is the largest standard error across blocks of 10 through 640 draws in powers of two times ten. The folded and rank-normalized split R̂ diagnostic was {obs["rhat_base"]:.4f}. Finite mixing and exploratory selection may add uncertainty. The entrant estimate uses the independent longer run. The initial screen and verifier v1.12 logpsi-check are included for comparison.

## AI involvement

The user proposed testing additional sizes. Codex selected the instances, implemented the transfer, ran the calculations and prepared these files.
'''
    log=dict(instance=inst,label=name,pilot=base,repeat=obs,logpsi_check=parity,
             energy_units="microhartree per electron",raw_series=code+'/'+prefix+'/metrics/confirm_'+name+'.npz')
    (destdir/'metadata.yaml').write_text(meta)
    (destdir/'README.md').write_text(readme)
    (destdir/'log.txt').write_text(json.dumps(log,indent=2,allow_nan=False)+'\n')
    print(destdir)
