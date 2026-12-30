"""mkns.py U commit outdir textfile: entry files from a finished verifier pair (or its first score alone)"""
import json,os,sys,hashlib
U,commit,out,txt=int(sys.argv[1]),*sys.argv[2:5]; I=f'square_144_P_60_{U}'; P=f"/home/user/v10/{'pair-002' if U==10 else 'pair-u15'}"
D=f'research/hubbard-backflow/entry/no-stripes/{I}'; sha=hashlib.sha256(open(f'/home/user/hb/{D}/state.npz','rb').read()).hexdigest()
plan=json.load(open(P+'/plan.json')); assert plan['provenance']['checkpoint_sha256']==sha
cards=[(n,json.load(open(f'{P}/{n}.json'))) for n in ('first','second') if os.path.exists(f'{P}/{n}.json')]; assert cards and all(c['qualified'] for _,c in cards)
both=len(cards)==2; summ=json.load(open(P+'/summary.json')) if both else None; assert not both or summ['passed'], summ
lp=json.loads(open(P+'/logpsi.log').read()[open(P+'/logpsi.log').read().index('{'):]); assert lp['pass']
c=cards[0][1]; E,sg,n=c['energy_per_site'],c['sigma_per_site'],c['n_samples']
def line(name,c):
    W=[f"{g['name']} ({g['status']}: {g['detail']})" for g in c['gates'] if g['status']!='pass']
    return f"{name} sampler, seed {c['seed']}: E/site {c['energy_per_site']:.6f} ± {c['sigma_per_site']:.6f}, {c['n_samples']:,} samples, status {c['status']}, {c['wall_s']/3600:.1f} h (next to another run). "+('Gates that do not pass: '+'; '.join(W)+'.' if W else 'All gates pass.')
runs='\n'.join('- '+line(a.capitalize(),b) for a,b in cards)
extra={10:'\n- An earlier pair of this state (seed 3094036547) stopped at 92,160 of 131,072 samples of its first run when the machine ran out of memory: -0.765576(62) at 90,112 samples. The verifier does not continue such a run, so this pair has new seeds. The only change is the number of chains that `host.cpp` keeps in memory.',15:''}[U]
listed={10:'-0.76179(5)',15:'-0.66690(5)'}[U]; old={10:('#253','-0.765174(79)'),15:('#254','-0.66863(12)')}[U]
own={10:'-0.76582(17)',15:'-0.66972(17)'}[U]; F={10:'F17',15:'F19'}[U]
fit={10:'on 5,120 samples of psi, then on 10,240 samples of the corrected state (326 coefficients)',15:'on 5,120 samples of psi, then on 5,120 samples of the corrected state (326 coefficients)'}[U]
start={10:'The tables start from our 12x12 stripe state at U = 10 (#253)',15:'The start is the state without stripes trained at U = 10, whose tables start from our 12x12 stripe state (#253)'}[U]
notrun='`ed-gate` and a run of the unchanged upstream verifier' if both else '`ed-gate` and a run of the unchanged upstream verifier. The second sampler (`score --second`) was started but has not finished, so this is not a verified pair'
V='jjoshua2/verifier 2.10.0 at 248067c, a fork of v1.14.3 with the warm-up of lattice runs restored'
R=f'''# Conditioned backflow without stripes, with a two-body response, on Hubbard/{I}

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy {E:.6f} ± {sg:.6f} per site, {n:,} samples, from our own verifier run.
The listed value is {listed} (VMC with hidden fermion Pfaffian states, Roth et al. 2025). Our earlier entry on this instance, {old[0]}, is a different state, with stripes: {old[1]}.

**State.** Psi(x) = psi(x) [c0 + sum_k c_k f_k(x)].

- psi is a paired state without stripes or magnetic moments: psi(x) = J(x) Pf[R(x) F R(x)^T] with R(x) = P_x B(x) E(x). F is the pair function of a weak d-wave field and is optimised with the rest.
- E(x) and B(x) are local gates that depend on the configuration, and every table is shared by all sites. It is the form of our entries on the 6-wide cells and extends the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)).
- f_k are two-electron operators on a site or a nearest-neighbour bond (density, spin, exchange, hops with a spectator, pair hops), placed inside the Pfaffian after a short smoothing in imaginary time. Their coefficients depend on the states of the two sites.

**What is new against {old[0]}.** The order. Before the response the state without stripes is level with the stripe or above it. The response lowers it by about 0.004 per site, the stripe by 0.002 to 0.003, and that turns the order round.

**Training.** Stochastic reconfiguration on this cell on a CPU ({30 if U==10 else 40} steps of 5,120 samples), then two linear fits of the coefficients, {fit}.
{start}. The first of that line come from our 6x16 entry (#225), whose orbitals and pair factors started from the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0), which are built on VarBench. The response follows entry #118 (scidis, MIT licence), whose state has a linear two-body response of this kind; no parameter of #118 is used.

**Code.** `{D}/` at the commit in `metadata.yaml`; the training scripts are listed in `research/hubbard-backflow/entry/response/README.md` and `research/hubbard-tilted/README.md`. `host_state.py` is the log Psi for the verifier: a `python:` state that compiles `host.cpp` with g++ on first use, in double precision.
Code and checkpoint are Apache-2.0.

## To run it

    python op_verify.py score --instance-file instance.json --state python:host_state.py:build --params state.npz --seed 1 --chunk-size 32768 --host-chunk 65536

It needs g++ and numpy's wheel, whose OpenBLAS it links. If the state's folder is read-only, it compiles into a temporary folder or `$QMBL_BUILD_DIR`. It keeps the matrices of up to {128 if U==10 else 512} chains, about {2 if U==10 else 8} GB of memory.

## Checks

Verifier: {V}.

{runs}{extra}
- The checks of our local energies pass (largest difference {max(k['max_abs_diff'] for _,c in cards for k in c['kernel_checks']):.1e}).
- `logpsi-check` passes on {lp['n']} configurations against the engine's evaluation from scratch (largest difference {lp['max_abs_dlog_abs']:.1e}).
- Our own sampler gave {own} from 10,240 samples before these runs. Our forecast ({F} in `research/hubbard-backflow/FORECASTS.md`, committed before the training) called the stripe the more likely winner and was wrong.
- Not run: {notrun}.

## AI involvement

Claude Opus 5.6 in Claude Code chose the method, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
'''
Y=f'''system: "Conditioned propagator backflow with a two-body response (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude Opus 5.6"
harness: "Claude Code"
instance: "Hubbard/{I}"
energy_per_site: {E:.6f}
sigma_per_site: {sg:.6f}
sigma_method: "chains"
samples: {n}
state:
  framework: "python"
  entry_point: "{D}/host_state.py:build"
  build: null
  kernel: null
  adapter: null
  code_url: "https://github.com/jjoshua2/open-problems/tree/{commit}"
  checkpoint_url: "https://github.com/jjoshua2/open-problems/raw/{commit}/{D}/state.npz"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {60 if both else 40}
  notes: "Rough estimate of training on this cell, the fits and measurement. Earlier states that the start goes back to, tests and discarded runs are not counted."
paper: null
date: "2026-12-30"
'''
rd=lambda f: open(f'{P}/{f}').read().strip()
L='Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.\n\n== verify.py pair, '+V+' ==\n'+'\n'.join(f'\n-- {a} --\n{rd(a+".log")}' for a,_ in cards)+'\n\n== logpsi-check ==\n'+rd('logpsi.log')+'\n'
T=f'''Hubbard/{I}: conditioned backflow without stripes, two-body response

<!-- claude-projects-attribution: {{"github_login":"jjoshua2"}} -->
_Requested by **M** · [project thread](https://claude.ai/code/project/chan_01D17CZKwGMc4xTck569aGhD?thread=cmsg_01D17CZKwGMc4xTck569aGhDTXsxK92dK8bgCvUyVT5xnX)_

**Instance:** Hubbard/{I}
**System:** Conditioned propagator backflow with a two-body response (Claude Code)
**AI involvement:** ai
**AI model and harness:** Claude Opus 5.6, Claude Code

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

**Energy per site: {E:.6f} ± {sg:.6f}.** The listed value is {listed} (Roth et al. 2025). Our earlier entry {old[0]} ({old[1]}) is a different state, with stripes; this one has none and is lower.

Our own runs, with {V}:

{runs}{extra}

Not run: {notrun}. The state runs on the CPU and has not been timed on a GPU host. Use a `--chunk-size` in the tens of thousands, because it is slow when asked in small batches.

The two-body response follows entry #118 (scidis, MIT licence); none of its parameters is used. The starting tables go back to our own states and to the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0). Details are in the README.

- [x] The entry is a folder `submissions/<model>/<instance>/<YYYY-MM-DD>_<team>_<method>/` with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the measurement log holds the output of the `logpsi` check.
- [ ] No earlier entry of this system on this instance: {old[0]} is ours and still open.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_017G5PMTxqfDNjA6AePQkAKV
'''
os.makedirs(out,exist_ok=True)
for f,s in (("README.md",R),("metadata.yaml",Y),("log.txt",L)): open(f"{out}/{f}","w").write(s)
open(txt,'w').write(T); print(E,sg,n,both)
