"""mkr.py COMMIT CELL RS...: entry folders and rows file of the carried state, for batch 3 (weights at research/heg3d-fcc/claude-q15-rounds/states/NAME/params.npz in COMMIT)"""
import sys,json,os,re,hashlib,subprocess,shutil
DAY=os.environ.get('DAY','2026-12-25'); sys.path.insert(0,'/home/claude/pub'); from mkb3 import branch,AI,BOX
W='/home/claude/rounds/w/'; CODE='c964ac0d62cc8e77b5f4a3876a5a2a696ea68882'; F='https://github.com/jjoshua2/open-problems'; commit,cell=sys.argv[1:3]; C={'178':(89,89),'226':(113,113),'274':(137,137),'130':(65,65),'184a':(115,69),'232':(145,87),'152':(133,19),'188':(141,47),'184b':(161,23),'140':(105,35),'244':(183,61),'216':(189,27)}[cell]; u,d=C; n=u+d
bars=json.load(open('/home/claude/q15/bars.json')); rows=[]
for R in [a for a in sys.argv[3:] if a!='push']:
    I=f'fcc_{n}_P_{u}_{d}_{R}'; o=json.load(open(f'{W}o{cell}_{R}.json')); D=f'/home/claude/rounds/out/{I}'; chk=open(D+'/logpsi.log').read(); assert '"pass": true' in chk; lp=json.loads(chk[chk.index('{'):])['max_abs_dlog_abs']; assert o['samples']>=8192
    E,S=o['energy'],o['error']; bar=(bars[I] if I in bars else bars[I[4:]])[0]*1e6; S=max(S,o['spread']/o['samples']**.5); pl=[l for l in open(f'/home/claude/q15/runs/s_h{cell}_{R}.log') if 'samples E' in l][-1]; m=re.search(r'samples E (\S+) \+- (\S+)',pl); V=[json.load(open(f)) for f in (f'/home/claude/q15/runs/v_{cell}_{R}_s{k}.json' for k in (1,2)) if os.path.exists(f)]
    if len(V)==2: w=[1/v['sigma_per_site']**2 for v in V]; pe,ps=sum(a*v['energy_per_site'] for a,v in zip(w,V))/sum(w)*1e6,sum(w)**-.5*1e6; pt='two full runs with the verifier\'s sampler, gates and statistics'
    else: pe,ps=float(m[1]),float(m[2]); pt='our own sampling'
    cr=''; cf=f'{W}cr{cell}_{R}.log'
    if os.path.exists(cf) and 'after' in open(cf).read():
        g=re.search(r'after (\d+) moves: far below ordinary log psi (\d+) (\[.*?\]) ; .*?highest log psi seen (-?[\d.]+) above',open(cf).read())
        if float(g[4])<0: top=" No chain ever had a log psi above the largest of 256 ordinary configurations."
        else:
            w=open(f'{W}cw{cell}_{R}.log').read(); assert 'done' in w; t=re.search(r'largest log psi (\S+) at .*?rs there (\d+)',w); o0=re.search(r'ordinary log psi (\S+) \+- (\S+), largest (\S+)',w); q=int(re.search(r'in the first 1024: (\d+)',w)[1]); assert int(t[2])<=q and abs(float(t[1])-float(o0[3])-float(g[4]))<.11,(t[2],q)
            top=f" The highest log psi that any chain reached was {g[4]} above the largest of 256 ordinary configurations, whose spread is {o0[2]}. It was reached with the cluster gone: no electron had more than {t[2]} other{'' if t[2]=='1' else 's'} within one rs, against up to {q} in ordinary configurations."
        cr=f"- Crowded starts: 72 chains began with a tight cluster of 4 to {n} electrons, squeezed to between 0.6 and 0.12 of its distances. After {g[1]} moves {'all' if g[2]=='0' else 72-int(g[2])} were back among ordinary configurations"+(f", and the other {'one was' if g[2]=='1' else g[2]+' were'} still loosening at a far lower log psi" if g[2]!='0' else '')+f".{top}\n"
    raw=open(D+'/params.npz','rb').read(); rel=f'research/heg3d-fcc/claude-q15-rounds/states/{I}/params.npz'; src=f'/home/claude/rounds/entry_{I}'; shutil.rmtree(src,ignore_errors=True); out=f'{src}/submissions/HEG3D/{I}/{DAY}_jjoshua2_rounds-spin-waves'; os.makedirs(out)
    open(out+'/README.md','w').write(f"""# Electrons that move in rounds, with waves of the spin density, on HEG3D/{I}

Prepared by an AI system (Claude in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy {E:.1f} ± {S:.1f}, from our own sampling, not from the verifier. The listed variational value is {bar:.1f} (Azadi and Drummond 2022), so this is {bar-E:.0f} lower. Our plain Slater-Jastrow-backflow state on this cell has {pe:.1f} ± {ps:.1f} ({pt}).

**State.** The form of our entries on 136 electrons ([#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465) to [#470](https://github.com/quantum-many-body-leaderboard/open-problems/pull/470)): exp(U) times one determinant of plane waves for each spin, at moved coordinates. About 1,780 numbers, the same count at any number of electrons.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours, separate for equal and opposite spins. Products of the sums enter U, and the electron moves along the vectors among them.
- Pair functions of all distances with the exact cusps.
- Waves of the charge density and of the spin density over the whole cell, in U and in the first move.
- Pairs of electrons of opposite spin are lifted from occupied to empty waves, with one law of 12 numbers for the amplitude.

**Nothing was trained on this cell with this form.** The state is our plain state of {n} electrons ({u} up, {d} down) at rs {R}, written in the numbers of the new form, plus what training of the new form changed at 136 electrons and the same density. Only the averages that the sums are measured from were set on this cell. At rs 50 with 184 electrons, twelve training steps after this gave no lower energy.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `train/` holds the compiled engine. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from {o['samples']:,} samples of our own sampler, {o['walkers']} chains after {o['burn']} moves of burn-in from samples close to the state. The numbers were fixed before, all samples count, and none is clipped. The two halves give {o['first_half']:.1f} and {o['second_half']:.1f}. The raw output is in `log.txt`.

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. On the same kind of state at 136 electrons and rs 30, its sampler gave -22654.3 ± 0.9 with 4,096 samples, against -22655.0 ± 0.6 from our own. In that short run the physics gates passed, and the gate on R-hat of log psi did not (1.147, with 32 samples per chain).

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations against the compiled engine (largest difference {lp:.0e}).
- Derivatives, gradient and Laplacian of the engine match automatic differentiation of the JAX version in small cells (`train/test_engine.py`).
{cr}
## AI involvement

Claude in Claude Code chose the terms, wrote the code, trained the states and measured them. The account owner set the goal and the general direction.
""")
    open(out+'/log.txt','w').write('Prepared by an AI system (Claude in Claude Code), not checked by a person.\n\n== own measurement, microhartree per electron ==\n'+json.dumps(o)+'\n'+open(f'{W}o{cell}_{R}.log').read().strip()+'\n\n== op_verify.py logpsi-check ==\n'+chk.strip()+'\n')
    open(out+'/metadata.yaml','w').write(f'''system: "Electrons moving in rounds with spin-density waves (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "FILL IN"
harness: "Claude Code"
instance: "HEG3D/{I}"
energy_per_site: {E*1e-6:.8f}
sigma_per_site: {S*1e-6:.8f}
sigma_method: "chains"
samples: {o['samples']}
state:
  framework: "jax"
  entry_point: "qmbl-gas-rounds-spin/state.py:build"
  build: null
  kernel: null
  adapter: null
  code_url: "{F}/tree/{CODE}"
  checkpoint_url: "{F}/raw/{commit}/{rel}"
  checkpoint_sha256: "{hashlib.sha256(raw).hexdigest()}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: 3
  notes: "Rough estimate of carrying the state to this cell and our own measurement. The training at 136 electrons and of the plain state is not counted."
paper: null
date: "{DAY}"
''')
    ti=f'HEG3D fcc, {n} electrons ({u} up, {d} down), rs {R}: electrons moving in rounds with spin-density waves'; br=f'submit-heg3d-fcc-{n}-{u}-{d}-rs{R}-rounds-spin-waves-{DAY.replace("-","")}'; meta,t=branch(br,src,ti)
    rows.append(dict(branch=br,meta=meta,title=ti,d=R,md=t,body=f"""**Instance:** HEG3D/{I}
**System:** Electrons moving in rounds with spin-density waves (Claude Code)
{AI}
The state gives {E:.1f} ± {S:.1f} microhartree per electron, from {o['samples']:,} samples of our own sampler. The verifier's `score` was not run. The listed variational value is {bar:.1f} (Azadi and Drummond 2022), so this is {bar-E:.0f} lower. It is {pe-E:.0f} below our plain Slater-Jastrow-backflow state on this cell, which is a separate entry.

It has the form of our 136-electron entries, #465 to #470. Nothing was trained on this cell with this form: what training changed at 136 electrons was added to our plain state here.

{BOX}- [x] It replaces no earlier entry of ours.
""")); print(I,round(E,1),round(S,1),'listed',round(bar-E,1),'plain',round(pe-E,1))
json.dump(rows,open(f'/home/claude/q15/out/rows_rounds{cell}.json','w'))
