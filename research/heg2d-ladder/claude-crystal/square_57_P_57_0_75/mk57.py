"""mk57.py COMMIT: packages the 57-electron crystal on the research branch and writes the entry"""
import sys,json,os,re,shutil,hashlib,subprocess
sys.path[:0]=['/home/claude/ver'];import op_verify  # v1.14.3: the research verifier combines only cards that its own unmodified program wrote
COM=sys.argv[1];H='/home/claude/cr57/';I='square_57_P_57_0_75';REL='research/heg2d-ladder/claude-crystal/'+I;B='/home/claude/br/'+REL;os.makedirs(B+'/checks',exist_ok=True)
inst=json.load(open('/home/claude/qmbl/data/HEG2D/'+I+'.json'));A,C=[json.load(open(H+f'w/score{k}.json')) for k in(1,2)];K=op_verify.combine(inst,A,C);json.dump(K,open(H+'w/combined.json','w'),indent=1)
Q=json.load(open(H+'cmp57.json'));assert Q['pass'] and A['qualified'] and C['qualified'] and K['verified'] and not K['problems'],(Q['pass'],A['status'],C['status'],K['verified'],K['problems'])
own=json.load(open(H+'w/own.json'));cr=json.load(open(H+'w/crowd_score1_7571.json'));assert cr['verdict']=='clear'
shutil.copytree(H+'train',B+'/train',dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.so','*.o'))
for f in('state.py','run.sh','fix57.py','crowd57.py','mk57.py'): shutil.copy(H+f,B)
shutil.copy(H+'w/params.npz',B);json.dump(inst,open(B+'/instance.json','w'),indent=1)
for a,b in(('score1.json','run1.json'),('score2.json','run2.json')): json.dump({k:v for k,v in json.load(open(H+'w/'+a)).items() if k!='host'},open(B+'/checks/'+b,'w'),indent=1)
for f in('combined.json','own.json','crowd_score1_7571.json','train.log','freeze.log','starts.log'): shutil.copy(H+'w/'+f,B+'/checks')
shutil.copy(H+'cmp57.json',B+'/checks/compare-evaluators.json');shutil.copy(H+'cmp57.npz',B+'/checks/compare-evaluators.npz')
u=lambda d:f"{d['energy_per_site']*1e6:.2f} ± {d['sigma_per_site']*1e6:.2f}"
def gates(d):
    o=[]
    for g in d['gates']+d['physics_gates']:
        if g.get('status')!='warn': continue
        s=g['detail'];o.append({'rhat':lambda:'R-hat '+re.search(r'= ([\d.]+)',s)[1],'tails':lambda:'tail index '+re.search(r'index ([\d.]+)',s)[1],'modes':lambda:'a group of chains with higher weight'}.get(g['name'],lambda:g['name'].replace('_',' '))())
    return ', '.join(o)
ld=max(float(re.search(r'most ([\d.e+-]+) Ha',d['local_energy_note'])[1]) for d in(A,C));best=min((r for r in inst['rows'] if r['bound_type']=='variational'),key=lambda r:r['energy']);n=57
url=f'https://github.com/jjoshua2/open-problems/tree/{COM}/{REL}';sha=hashlib.sha256(open(B+'/params.npz','rb').read()).hexdigest();e,s=K['energy_per_site'],K['sigma_per_site'];frz=open(H+'w/freeze.log').read();un=float(re.search(r'2000: ([\d.]+) not ordered',frz)[1]);chk=Q['checks']
md=f"""# HEG2D/{I}: floating crystal with one extra electron

**New entry, not an update.** Energies are microhartree per electron, lengths are in units of rs. The best open entry for this cell, [#177](https://github.com/quantum-many-body-leaderboard/open-problems/pull/177), holds a liquid state of ours at -13471.52 ± 0.15. The state here is another form and lies {abs(e*1e6+13471.52):.0f} lower. That entry is not changed.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant, all spins are alike

The triangular lattice that fits this square cell best has 56 sites. 56 electrons form that crystal and the 57th runs through it.

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums smooth short-ranged functions over its neighbours at their present places. It adds to U a pair function and products of these sums, and moves along its vectors, along tensor times vector, and by terms that depend on what each partner sees of its own neighbours.
- **Orbitals.** 56 are sums of plane waves, one for each class of waves that differ by reciprocal vectors of the lattice. The last one is a single plane wave.
- **The crystal knows its order.** The strength Q of the lattice's density waves enters U and the moves as a polynomial.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so nothing is lost by pinning it.
- **Ramp towards order.** A term set by hand drives random starts to the crystal: U gets -A N (1 - Q/b)^3 for Q < b, with A = 0.43 and b = 0.393. It costs 0.46 ± 0.09 in the crystal at rest.
- 545 trained numbers. The same form as our entry [#445](https://github.com/quantum-many-body-leaderboard/open-problems/pull/445) for 69 electrons.

**Training.** The start was the state of #445, carried to this cell by scaling rules, with the value of the last pair function at zero distance repaired. Then 2 steps that only measured and 23 steps with 2,048 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores.

## Measurement

**{u(K)}**, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, warm-up, statistics and gate code of our fork's research verifier ({A['verifier'].replace(' (',', ').rstrip(')')}) with our own compiled code for the state:

| Run | Sampler | Seed | Samples | Energy | Status |
|---|---|---:|---:|---:|---|
| 1 | all-electron moves | {A['seed']} | {A['n_samples']:,} | {u(A)} | qualified, warnings: {gates(A)} |
| 2 | one-electron moves (second sampler) | {C['seed']} | {C['n_samples']:,} | {u(C)} | qualified, warnings: {gates(C)} |

They agree within {K['agreement_sigmas']:.1f} standard errors, and the combination rule of verifier v1.14.3 reports no problems. Our own sampler, with moves along the drift, gives {own['energy']:.2f} ± {own['error']:.2f} on {own['samples']:,} other samples. **The tail warnings mean that the stated errors can be too small:** rare configurations close to a zero of psi have extreme local energies.

**Warm-up.** The research verifier makes the warm-up longer when the steps are short: {A['n_burn']:,} moves in run 1. After 2,000 moves from random starts, the shortest warm-up, {100*(1-un):.0f} % of 256 chains of our own were ordered, and their energy was within 1 of the crystal at rest.

**Two parts were replaced** to make the runs possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to {ld:.0e} Ha on samples of each run. The samplers' log|psi| comes from a compiled copy of `state.py`, which agrees to 1e-9 on 64 random configurations. The research verifier's `compare-evaluators` compared this code with the published state on {Q['n']} configurations: log|psi| to {chk['logabs']['max_abs'] if 'logabs' in chk else max(v['max_abs'] for v in chk.values()):.0e}. **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

This is {(best['energy']/n-e)*1e6:.0f} below the listed variational value, {best['energy']/n*1e6:.1f} ± {best['sigma']/n*1e6:.1f} (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 128 samples of run 1 each got a cluster of 4 to 57 electrons squeezed to 0.6 to 0.12 of its size and walked on for {cr['moves']:,} moves. {cr['dissolved']} clusters dissolved. The other {cr['crowded_low']} have a log|psi| of at most {cr['crowded_low_highest_log_psi']:.0f}, against {cr['ordinary']['median_log_psi']:.0f} ± {cr['ordinary']['robust_sd']:.0f} in ordinary configurations, so they carry no weight.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: {url}
"""
ya=f"""system: "Floating crystal with three rounds of backflow"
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
  cpu_core_hours: 12
  notes: "Training, our own sampling and both full measurements. Training of the 69-electron state it started from is not counted."
paper: null
date: "2026-12-29"
"""
O='/mnt/project-files/heg2d-ib/entry-pm/57c75/submissions/HEG2D/'+I+'/2026-12-29_jjoshua2_floating-crystal';os.makedirs(O,exist_ok=True)
lo='=== op_verify.py logpsi-check ===\n'+open(H+'w/logpsi.log').read()
for k in(1,2): lo+=f'\n=== run {k}: {A["verifier"]}, sampler and gates, own Laplacian and compiled log psi ===\n'+open(H+f'w/score{k}.log').read()
lo+='\n=== combination of both runs ===\n'+json.dumps(K,indent=1)+'\n';lo=re.sub(r'(?m)^/home/\S+: \w*Warning.*\n(^  .*\n)?','',lo);lo=re.sub(r'(?m)^.*"host":.*\n','',lo);print('lines to look at:',[l[:200] for l in lo.split('\n') if '/home/' in l or '@' in l])
for f,t in(('README.md',md),('metadata.yaml',ya),('log.txt',lo)): open(O+'/'+f,'w').write(t)
open(B+'/README.md','w').write(md);print(u(K),K['agreement_sigmas'],K['problems'],{k:v['max_abs'] for k,v in chk.items()})
