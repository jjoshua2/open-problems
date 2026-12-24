"""mkentry.py CELL COMMIT : packages the state on the research branch and writes the entry (README.md, metadata.yaml, log.txt) from the score files"""
import sys,json,re,hashlib,os,shutil,numpy as np
c,COM=sys.argv[1:3];n,rs=map(int,c.split('b'));h=n//2;inst=f'square_{n}_P_{h}_{h}_{rs}';I=json.load(open('info.json'))[c];REL=f'research/heg2d-ladder/claude-iterated-backflow/{inst}';B='/home/claude/br/'+REL;os.makedirs(B+'/checks',exist_ok=True);T=os.path.dirname(B)+'/train';os.makedirs(T,exist_ok=True)
A,C,K=[json.load(open(f'sc/{c}_{x}.json')) for x in('1','2','comb')]; assert K['verified'] and not K['problems'] and A['qualified'] and C['qualified'],(K['problems'],A['status'],C['status'])
for f in ('model.py','vmc.py','resize.py','transfer.py','pocket.py','crowd.py','export.py','parity.py','score_fast.py','cpsi.py','psi.cpp','cell.sh','finish.sh','mkentry.py'): shutil.copy(f,T)
shutil.copy('state.py',B);shutil.copy(f'params_{c}.npz',B+'/params.npz');shutil.copy(f'inst{c}.json',B+'/instance.json')
for k in '12': json.dump({q:v for q,v in json.load(open(f'sc/{c}_{k}.json')).items() if q!='host'},open(f'{B}/checks/run{k}.json','w'),indent=1)
shutil.copy(f'sc/{c}_comb.json',B+'/checks/combined.json');shutil.copy(f't{c}.pocket',B+'/checks/pocket.txt');shutil.copy(f't{c}.crowd',B+'/checks/crowd.txt')
f=lambda v:f'{v:.8f}';F=lambda d:f"{f(d['energy_per_site'])} +- {f(d['sigma_per_site'])}";ver=re.search(r'v[\d.]+',A['verifier'])[0]
def st(d):
    w=[g for g in d['gates'] if g['status']=='warn'];assert not [g for g in d['gates'] if g['status'] not in('pass','warn')]
    if not w: return 'pass on every gate'
    o=[]
    for g in w:
        s=g['detail']
        if g['name']=='rhat': o.append('R-hat '+f"{float(re.search(r'= ([\d.]+)',s)[1]):.3f}")
        elif g['name']=='tails': o.append('tail index '+f"{float(re.search(r'index ([\d.]+)',s)[1]):.1f}")
        elif g['name']=='modes': o.append('a group of chains with higher weight')
        elif g['name']=='kinetic_estimators': o.append('the two kinetic energy estimators')
        elif g['name']=='thermalisation': o.append('thermalisation')
        elif g['name']=='ess': o.append('effective sample size')
        else: o.append(g['name'])
    return 'qualified, '+(', '.join(o[:-1])+' and '+o[-1] if len(o)>1 else o[0])+(' is a warning' if len(o)==1 else ' are warnings')
ld=max(float(re.search(r'most ([\d.e+-]+) Ha',d['local_energy_note'])[1]) for d in(A,C)); rows=[r for r in json.load(open(f'inst{c}.json'))['rows']]
best=min((r for r in rows if r['bound_type']=='variational'),key=lambda r:r['energy']);ref=re.search(r'^(.*?), .*\((\d{4})\)',best['reference']) or ['',best['reference'].split(',')[0],'2026 entry on this leaderboard'];dg=8 if best['sigma']/n<1e-5 else 5
pk=open(f't{c}.pocket').read();nb=[int(x) for x in re.findall(r'nbad (\d+)',pk)];cr=open(f't{c}.crowd').read();ordm=float(re.search(r'ordinary log psi .*max ([\d.-]+)',cr)[1]);hi=float(re.search(r'highest log psi seen in any chain ([\d.-]+)',cr)[1]);left=int(re.search(r'further than [\d.]+ Ha: (\d+)',cr)[1])
last=int(re.findall(r'chains above 8: (\d+)',cr)[-1]);lk=re.search(r'their log psi at most (-?\d+), ordinary at least (-?\d+)',cr);lg=lambda p:[l for l in open(p) if ' E ' in l]
s1,s2=len(lg(I['logs'][0])),len(lg(I['logs'][1]));npar=sum(v.size for v in np.load(f'params_{c}.npz').values())
zz=sorted({int(a) for a in re.findall(r'\((\d+), 0\.12\)',(re.search(r'still packed.*',cr) or [''])[0])});sz=' or '.join(map(str,zz)) if zz else ''
crowd=('2,048 chains from uniform random positions '+('all reached ordinary configurations.' if nb[-1]==0 else f'were run; at each of the last checks at most {max(nb[-4:])} stood far from the usual energy.'))+f' In 252 more chains, a tight cluster of 4 to {n} electrons was the start. '+('All dissolved.' if last==0 else f'{252-last} dissolved. The other {last} started with {sz} electrons squeezed to an eighth of their spacing, and their log|psi| is at most {lk[1]}, against at least {lk[2]} in ordinary chains, so they carry no weight.')+f' The highest log|psi| in any of them was {hi:.1f}, against {ordm:.1f} in 1,024 ordinary configurations.'
url=f'https://github.com/jjoshua2/open-problems/tree/{COM}/{REL}';e,s=f(K['energy_per_site']),f(K['sigma_per_site'])
md=f"""# HEG2D/{inst}: repeated backflow with three-electron terms

**Update.** {I['first']}

**State.** The same form as our entry for 58 electrons at rs 5: plane-wave determinants of electron positions that are moved in three stages. Each stage sums learned scalar, vector and quadrupole functions over the other electrons, with even radial weights that vanish at half the cell. A layer of 12 tanh units per electron turns the rotation invariants of these sums into a bounded amplitude and into the size of the next move. No stage moves an electron by more than 0.9 rs. Pair terms, and plane-wave pair and backflow terms over six shells, complete it. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. {npar:,} parameters, real, zero twist.

**Training.** The weights of our 58-electron state at rs {rs} were carried over: each radial function as the same function of r / rs in this cell, and the plane-wave terms as functions of the wave number. {I['carried']} Then stochastic reconfiguration on 4 CPU cores, {s1} and {s2} steps with {I['nw']:,} samples each. In the second part, extra walkers started from crowded positions.

## Measurement

{e} +- {s} Ha per electron, from two runs of the verifier's electron-gas code ({ver}) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | {A['seed']} | {A['n_samples']:,} | {F(A)} | {st(A)} |
| 2 | one-electron moves (second sampler) | {C['seed']} | {C['n_samples']:,} | {F(C)} | {st(C)} |

They agree within {K['agreement_sigmas']:.1f} standard errors, and the verifier's combination reports no problems.{I.get('check','')}

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to {ld:.0e} Ha on 64 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

This is {(best['energy']/n-K['energy_per_site'])*1e6:.0f} microhartree per electron below the best listed variational value, {best['energy']/n:.{dg}f} +- {best['sigma']/n:.{dg}f} ({ref[1]}, {ref[2]}).{I.get('remark','')}

**Crowded configurations.** {crowd}

**Cost for the verifier.** Its generic Laplacian needed about 0.25 GB per sample at 58 electrons, and more here.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: {url}
"""
sha=hashlib.sha256(open(B+'/params.npz','rb').read()).hexdigest()
ya=f"""system: "Iterated backflow with three-electron terms"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude"
harness: "Claude Code"
instance: "HEG2D/{inst}"
energy_per_site: {e}
sigma_per_site: {s}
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
  cpu_core_hours: {I['cpu']}
  notes: "Training and both full measurements. Training of the 58-electron state is not counted."
paper: null
date: "2026-12-24"
"""
O=f'/mnt/project-files/heg2d-ib/entry/{c}/submissions/HEG2D/{inst}/2026-12-24_jjoshua2_iterated-backflow';os.makedirs(O,exist_ok=True)
lo='=== op_verify.py logpsi-check (official program, state exported and run in its child process) ===\n'+open(f'sc/{c}.logpsi').read()
for i in '12': lo+=f'\n=== run {i}: verifier {ver} sampler and gates, own Laplacian ===\n'+open(f'sc/{c}_{i}.log').read()
lo+='\n=== combination of both runs ===\n'+open(f'sc/{c}_comb.json').read()+'\n';lo=re.sub(r'(?m)^/home/\S+: \w*Warning.*\n(^  .*\n)?','',lo);lo=re.sub(r'(?m)^.*"host":.*\n','',lo);bad=[l for l in lo.split('\n') if '/home/' in l or '@' in l];print('lines to look at',bad[:4])
for q,t in(('README.md',md),('metadata.yaml',ya),('log.txt',lo)): open(f'{O}/{q}','w').write(t)
print(md[:200],e,s)
