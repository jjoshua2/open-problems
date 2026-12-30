"""mk69.py RS COMMIT: packages a 69-electron rounds liquid on the research branch and writes the entry"""
import sys,json,os,re,shutil,hashlib,subprocess
sys.path[:0]=['/home/claude/ver'];import op_verify  # v1.14.3: the research verifier combines only cards that its own unmodified program wrote
r,COM=sys.argv[1:3];H='/home/claude/cr57/';W=f'/home/claude/rl/w69p{r}/';I=f'square_69_P_69_0_{r}';REL='research/heg2d-ladder/claude-rounds-liquid/'+I;B='/home/claude/br/'+REL;os.makedirs(B+'/checks',exist_ok=True)
inst=json.load(open('/home/claude/qmbl/data/HEG2D/'+I+'.json'));A,C=[json.load(open(W+f'score{k}.json')) for k in(1,2)];K=op_verify.combine(inst,A,C);json.dump(K,open(W+'combined.json','w'),indent=1)
Q=json.load(open(W+'cmp.json'));assert Q['pass'] and A['qualified'] and C['qualified'] and K['verified'] and not K['problems'],(Q['pass'],A['status'],C['status'],K['verified'],K['problems'])
own=json.load(open(W+'own.json'));cr=json.load(open(W+'crowd_score1_7751.json'));assert cr['verdict']=='clear'
shutil.copytree(H+'train',B+'/train',dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.so','*.o'))
shutil.copy(H+'state.py',B)
for f in('q69.sh','q69s.sh','fix69.py','crowd69.py','mk69.py','prec.py'): shutil.copy('/home/claude/rl/'+f,B)
shutil.copy(W+'params.npz',B);json.dump(inst,open(B+'/instance.json','w'),indent=1)
for a,b in(('score1.json','run1.json'),('score2.json','run2.json')): json.dump({k:v for k,v in json.load(open(W+''+a)).items() if k!='host'},open(B+'/checks/'+b,'w'),indent=1)
for f in('combined.json','own.json','crowd_score1_7751.json','train.log','starts.log','own.log'): shutil.copy(W+''+f,B+'/checks')
shutil.copy(W+'cmp.json',B+'/checks/compare-evaluators.json');shutil.copy(W+'cmp.npz',B+'/checks/compare-evaluators.npz')
u=lambda d:f"{d['energy_per_site']*1e6:.2f} ± {d['sigma_per_site']*1e6:.2f}"
def gates(d):
    o=[]
    for g in d['gates']+d['physics_gates']:
        if g.get('status')!='warn': continue
        s=g['detail'];o.append({'rhat':lambda:'R-hat '+re.search(r'= ([\d.]+)',s)[1],'tails':lambda:'tail index '+re.search(r'index ([\d.]+)',s)[1],'modes':lambda:'a group of chains with higher weight'}.get(g['name'],lambda:g['name'].replace('_',' '))())
    return ', '.join(o)
ld=max(float(re.search(r'most ([\d.e+-]+) Ha',d['local_energy_note'])[1]) for d in(A,C));best=min((r for r in inst['rows'] if r['bound_type']=='variational'),key=lambda r:r['energy']);n=69;OLD={'10':(441,-84802.27,.43),'20':(443,-46301.06,.24)}[r]
url=f'https://github.com/jjoshua2/open-problems/tree/{COM}/{REL}';sha=hashlib.sha256(open(B+'/params.npz','rb').read()).hexdigest();e,s=K['energy_per_site'],K['sigma_per_site'];chk=Q['checks']
st=lambda d:'qualified, warnings: '+gates(d) if gates(d) else 'passes every gate'
CROWD=f"{cr['dissolved']} clusters dissolved."+(f" The other {cr['crowded_low']} have a log|psi| of at most {cr['crowded_low_highest_log_psi']:.0f}, against {cr['ordinary']['median_log_psi']:.0f} ± {cr['ordinary']['robust_sd']:.0f} in ordinary configurations, so they carry no weight." if cr['crowded_low'] else '')
md=f"""# HEG2D/{I}: liquid in three rounds of backflow

**New entry, not an update.** Energies are microhartree per electron. This cell also has our open entry [#{OLD[0]}](https://github.com/quantum-many-body-leaderboard/open-problems/pull/{OLD[0]}), an iterated-backflow state at {OLD[1]:.2f} ± {OLD[2]:.2f}. The state here is of another form and lies {OLD[1]-e*1e6:.1f} ± {((s*1e6)**2+OLD[2]**2)**.5:.1f} lower. That entry is not changed.

## The state

    psi = exp(U) (1 + 1/2 sum_ij W_ab(r_ij) d_ia d_jb) det[phi_k(X_i)]        one determinant, all spins are alike

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. In the next order two electrons also move together. That gives the factor with W, and for each plane wave q of electron i a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers set W and S.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.
- 536 trained numbers. The same form as our entry [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) for 37 electrons.

**Training.** The start was our state of the same form for 57 electrons at the same density, carried to this cell by scaling rules. Then 40 steps with 2,048 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores.

## Measurement

**{u(K)}**, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, warm-up, statistics and gate code of our fork's research verifier ({A['verifier'].replace(' (',', ').rstrip(')')}) with our own compiled code for the state:

| Run | Sampler | Seed | Samples | Energy | Status |
|---|---|---:|---:|---:|---|
| 1 | all-electron moves | {A['seed']} | {A['n_samples']:,} | {u(A)} | {st(A)} |
| 2 | one-electron moves (second sampler) | {C['seed']} | {C['n_samples']:,} | {u(C)} | {st(C)} |

They agree within {K['agreement_sigmas']:.1f} standard errors, and the combination rule of verifier v1.14.3 reports no problems. Our own sampler, with moves along the drift, gives {own['energy']:.2f} ± {own['error']:.2f} on {own['samples']:,} other samples.

**Two parts were replaced** to make the runs possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to {ld:.0e} Ha on samples of each run. The samplers' log|psi| comes from a compiled copy of `state.py`. The research verifier's `compare-evaluators` ({Q['verifier'].split(' (')[0]}) compared this code with the published state on {Q['n']} configurations, 16 of them samples of the two runs: log|psi| agrees to {chk['log_abs']['max_abs']:.0e}, the sign everywhere and the kinetic energy to {chk['kinetic']['max_abs']:.0e} Ha. **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

This is {(best['energy']/n-e)*1e6:.0f} below the listed variational value, {best['energy']/n*1e6:.1f} ± {best['sigma']/n*1e6:.1f} (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 128 samples of run 1 each got a cluster of 4 to 69 electrons squeezed to 0.6 to 0.12 of its size and walked on for {cr['moves']:,} moves. {CROWD}

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: {url}
"""
ya=f"""system: "Liquid in three rounds of backflow"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude"
harness: "Claude Code"
instance: "HEG2D/{I}"
energy_per_site: {e:.9f}
sigma_per_site: {s:.9f}
sigma_method: "chains"
samples: {A['n_samples']+C['n_samples']}
state:
  framework: "jax"
  entry_point: "state.py:build"
  build: null
  kernel: null
  code_url: "{url}"
  checkpoint_url: "{url.replace('/tree/','/raw/')}/params.npz"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4 CPU cores, no GPU"
  gpu_hours: 0
  cpu_core_hours: 14
  notes: "Training, our own sampling and both full measurements. Training of the 57-electron state it started from is not counted."
paper: null
date: "2026-12-30"
"""
O='/mnt/project-files/heg2d-ib/entry-pm/69l'+r+'/submissions/HEG2D/'+I+'/2026-12-30_jjoshua2_rounds-liquid';os.makedirs(O,exist_ok=True)
lo='=== op_verify.py logpsi-check ===\n'+open(W+'logpsi.log').read()
for k in(1,2): lo+=f'\n=== run {k}: {A["verifier"]}, sampler and gates, own Laplacian and compiled log psi ===\n'+open(W+f'score{k}.log').read()
lo+='\n=== combination of both runs ===\n'+json.dumps(K,indent=1)+'\n';lo=re.sub(r'(?m)^/home/\S+: \w*Warning.*\n(^  .*\n)?','',lo);lo=re.sub(r'(?m)^.*"host":.*\n','',lo);print('lines to look at:',[l[:200] for l in lo.split('\n') if '/home/' in l or '@' in l])
for f,t in(('README.md',md),('metadata.yaml',ya),('log.txt',lo)): open(O+'/'+f,'w').write(t)
open(B+'/README.md','w').write(md);print(u(K),K['agreement_sigmas'],K['problems'],{k:v['max_abs'] for k,v in chk.items()})
