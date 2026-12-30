"""mkentry.py CELL COMMIT : packages the state on the research branch and writes the entry (README.md, metadata.yaml, log.txt) from the score files"""
import sys,json,re,hashlib,os,shutil,numpy as np
c,COM=sys.argv[1:3];P='p' in c;n,rs=map(int,c.replace('p','b').split('b'));h=n//2;inst=f'square_{n}_P_{n}_0_{rs}' if P else f'square_{n}_P_{h}_{h}_{rs}';I=json.load(open('info.json'))[c];REL=f"research/heg2d-ladder/{'claude-iterated-polarized' if P else 'claude-pair-motion'}/{inst}";B='/home/claude/br/'+REL;os.makedirs(B+'/checks',exist_ok=True);T=os.path.dirname(B)+'/train';os.makedirs(T,exist_ok=True)
A,C,K=[json.load(open(f'sc/{c}_{x}.json')) for x in('1','2','comb')]; assert K['verified'] and not K['problems'] and A['qualified'] and C['qualified'],(K['problems'],A['status'],C['status'])
Q=json.load(open(f'cmp/{c}.json'));assert Q['pass'];KC='c43c0cf500b5a6953587616e3f836947b48a5a0b';X=('bx/' if P else '')+'qmbl-heg2d-pair-motion/train/'
for f in os.listdir(X):
    if f.endswith(('.py','.cpp','.hpp')): shutil.copy(X+f,T)
for f in ('cmpev.py','cmp.sh','mix.py','factor.py','modes.py','run.sh','mkentry.py','finish.sh'): shutil.copy(f,T)
shutil.copy('state_pm.py',B+'/state.py');shutil.copy(f'sc/{c}.npz',B+'/params.npz');shutil.copy(f'inst{c}.json',B+'/instance.json')
for k in '123'[:2+os.path.exists(f'sc/{c}_3.json')]: json.dump({q:v for q,v in json.load(open(f'sc/{c}_{k}.json')).items() if q!='host'},open(f'{B}/checks/run{k}.json','w'),indent=1)
shutil.copy(f'sc/{c}_comb.json',B+'/checks/combined.json');shutil.copy(f'cmp/{c}.json',B+'/checks/compare-evaluators.json');shutil.copy(f'cmp/{c}.npz',B+'/checks/compare-evaluators.npz');shutil.copy(f'x{c}.pocket',B+'/checks/pocket.txt');shutil.copy(f'x{c}.crowd',B+'/checks/crowd.txt')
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
LD=max(float(re.search(r'largest difference ([\d.e+-]+)',open(f'sc/{c}_{k}.log').read())[1]) for k in '12');ld=max(float(re.search(r'most ([\d.e+-]+) Ha',d['local_energy_note'])[1]) for d in(A,C)); rows=[r for r in json.load(open(f'inst{c}.json'))['rows']]
best=min((r for r in rows if r['bound_type']=='variational'),key=lambda r:r['energy']);ref=re.search(r'^(.*?), .*\((\d{4})\)',best['reference']) or ['',best['reference'].split(',')[0],'2026 entry on this leaderboard'];dg=8 if best['sigma']/n<1e-5 else 5
pk=open(f'x{c}.pocket').read();nb=[int(x) for x in re.findall(r'nbad (\d+)',pk)];cr=open(f'x{c}.crowd').read();ordm=float(re.search(r'ordinary log psi .*max ([\d.-]+)',cr)[1]);hi=float(re.search(r'highest log psi seen in any chain ([\d.-]+)',cr)[1]);left=int(re.search(r'further than [\d.]+ Ha: (\d+)',cr)[1])
lg=lambda p:[l for l in open(p) if ' E ' in l]
s1=len(lg(f'x{c}.log'));Z=np.load(f'sc/{c}.npz');npar=sum(v.size for v in Z.values());ncl=0 if P else int((Z['cl']!=0).sum());sq=re.search(r'still packed: (\d+) chains (\[.*?\]) their log psi at most (-?\d+), ordinary at least (-?\d+)',cr)
crowd=('2,048 chains from uniform random positions '+('all reached ordinary configurations.' if max(nb[-4:])==0 else f'were run; at each of the last four checks at most {max(nb[-4:])} stood far from the usual energy.'))+I.get('crowdnote','')+f' In 252 more chains, a tight cluster of 4 to {n} electrons was the start, squeezed to between 0.6 and 0.12 of its size. '
if not sq: crowd+='All dissolved.'
else:
    left=int(sq[1]);z=eval(sq[2]);sm=min(a for a,_ in z);hi_=max(b for _,b in z)
    crowd+=f'{252-left} dissolved. The other {left} started with '+(f'all {n} electrons' if sm==n else f'{sm} or more electrons')+f' squeezed to {hi_:g} or less, and their log|psi| is at most {sq[3]}, against at least {sq[4]} in ordinary chains, so they carry no weight.'
crowd+=f' The highest log|psi| in any of the 252 chains was {hi:.1f}, against {ordm:.1f} in 1,024 ordinary configurations.'
url=f'https://github.com/jjoshua2/open-problems/tree/{COM}/{REL}';e,s=f(K['energy_per_site']),f(K['sigma_per_site'])
PAIR=f"""## The state

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by them; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density and of the spin density. The contact slopes (1 for unlike spins, 1/3 for like spins) are exact.
- **First sum:** two electrons of opposite spin move together. T couples their momenta along the line between them, S widens each one's position.
- **Second sum:** pairs of opposite spin lifted from occupied to empty waves with the same total momentum. One rule with 12 numbers covers every such pair, and {ncl} classes near the Fermi surface have a number of their own on top.
- No product of an up and a down determinant can hold either sum.
- {npar:,} parameters, real, zero twist. The same form as our entries [#346](https://github.com/quantum-many-body-leaderboard/open-problems/pull/346) and [#349](https://github.com/quantum-many-body-leaderboard/open-problems/pull/349).
"""
ONE=f"""## The state

    psi = exp(U) det[phi_k(X)]

All electrons have the same spin, so there is one determinant of plane waves.

- **X** are moved coordinates: three stages of backflow. In every stage an electron is moved by its neighbours, with amplitudes from a small network of three-electron features, and the next stage starts from the moved positions.
- **U** holds pair and three-electron terms and the six longest waves of the density. The contact slope of like spins, 1/3, is exact.
- {npar:,} parameters, real, zero twist. The same form as our entries [#446](https://github.com/quantum-many-body-leaderboard/open-problems/pull/446) and [#443](https://github.com/quantum-many-body-leaderboard/open-problems/pull/443).
"""
md=f"""# HEG2D/{inst}: {'iterated backflow' if P else 'iterated backflow with correlated pair motion'}

**{'New entry, not an update' if I.get('new') else 'Update'}.** {I['first']}

{ONE if P else PAIR}
**Training.** {I['before']} Then {I['sr']} steps of stochastic reconfiguration with 2,048 walkers and {s1} steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores. The weights are the mean over the last {s1//2} steps.

## Measurement

{e} +- {s} Ha per electron, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, statistics and gate code of {I.get('verifier',f'the verifier ({ver})')} with our own compiled energy code, on our own machine:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves{I.get('sampler1','')} | {A['seed']} | {A['n_samples']:,} | {F(A)} | {st(A)} |
| 2 | one-electron moves (second sampler){I.get('sampler2','')} | {C['seed']} | {C['n_samples']:,} | {F(C)} | {st(C)} |

They agree within {K['agreement_sigmas']:.1f} standard errors, and {'the combination rule of verifier v1.14.3' if I.get('verifier') else "the verifier's combination"} reports no problems.{I.get('check','')}

**{I.get('nchg','Two changes')} to the verifier's code**, {I.get('why','to make this possible on a CPU')}. The local energy came from our own exact Laplacian. It equals the verifier's to {ld:.0e} Ha on {re.search(r'on (\d+) samples',A['local_energy_note'])[1]} samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to {LD:.0e} on 64 random configurations. {I.get('own','The samplers, burn-in, gates and statistics are the verifier\'s own.')} The research verifier of our fork ({Q['verifier'].split(' (')[0]}, `compare-evaluators`) compared that compiled code with the published state on {Q['n']} configurations, 16 of them samples of the two runs: log|psi| agrees to {Q['checks']['log_abs']['max_abs']:.0e}, the sign everywhere and the kinetic energy to {Q['checks']['kinetic']['max_abs']:.0e} Ha. The compiled code is `engine.cpp` at [{KC[:8]}](https://github.com/jjoshua2/open-problems/blob/{KC}/research/heg2d-ladder/claude-pair-motion/train/engine.cpp). **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

This is {(best['energy']/n-K['energy_per_site'])*1e6:.0f} microhartree per electron below the best listed variational value, {best['energy']/n:.{dg}f} +- {best['sigma']/n:.{dg}f} ({ref[1]}, {ref[2]}).{I.get('remark','')}

**Crowded configurations.** {crowd}

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the {'entry' if I.get('new') else 'update'}.

Code, weights and both score files: {url}
"""
sha=hashlib.sha256(open(B+'/params.npz','rb').read()).hexdigest()
ya=f"""system: "{'Iterated backflow' if P else 'Iterated backflow with correlated pair motion'}"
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
  notes: "Training and both full measurements. Training of the states it started from is not counted."
paper: null
date: "{I['date']}"
"""
O=f'/mnt/project-files/heg2d-ib/entry-pm/{c}/submissions/HEG2D/{inst}/{I['date']}_jjoshua2_'+('iterated-backflow' if P else 'pair-motion');os.makedirs(O,exist_ok=True)
lo='=== op_verify.py logpsi-check (official program, state exported and run in its child process) ===\n'+open(f'sc/{c}.logpsi').read()
for i in '123'[:2+os.path.exists(f'sc/{c}_3.log')]: lo+=f'\n=== run {i}: {A['verifier'] if I.get('verifier') else 'verifier '+ver}, sampler and gates, own Laplacian{I.get('runnote',{}).get(i,'')} ===\n'+open(f'sc/{c}_{i}.log').read()
lo+='\n=== combination of both runs ===\n'+open(f'sc/{c}_comb.json').read()+'\n';lo=re.sub(r'(?m)^/home/\S+: \w*Warning.*\n(^  .*\n)?','',lo);lo=re.sub(r'(?m)^.*"host":.*\n','',lo);bad=[l for l in lo.split('\n') if '/home/' in l or '@' in l];print('lines to look at',bad[:4])
for q,t in(('README.md',md),('metadata.yaml',ya),('log.txt',lo)): open(f'{O}/{q}','w').write(t)
print(md[:200],e,s)
