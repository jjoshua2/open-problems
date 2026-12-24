# python entry.py N RS [CODE_SHA] : writes the entry folder (code side) and the submission folder from runs/v_N_RS_s1.json, _s2.json
import re,sys,json,os,hashlib,numpy as np,subprocess
n,rs=int(sys.argv[1]),sys.argv[2]; sha=sys.argv[3] if len(sys.argv)>3 else 'PIN_SHA'; m=n//2; cell=f'sc_{n}_P_{m}_{m}_{rs}'; root='/home/claude/q14b/research/heg3d-cubes/claude-q14/longrange/entries/'+cell; sub=f'/home/claude/q14c/sub/{cell}'; os.makedirs(sub,exist_ok=True)
if not os.path.exists(root+'/params.npz'): subprocess.run([sys.executable,'pack.py',f'runs/{os.environ.get("RUN","d")}{n}_{rs}.npz',str(n),rs,root],check=True)
a,b=[json.load(open(f'runs/v_{n}_{rs}_s{k}.json')) for k in (1,2)]; E=np.array([a['energy_per_site'],b['energy_per_site']]); s=np.array([a['sigma_per_site'],b['sigma_per_site']]); w=1/s**2; e=(E@w)/w.sum(); se=w.sum()**-.5; UP=json.load(open('upd.json')).get(f'{n}_{rs}'); bar,sb=(np.array((UP['var'] or UP['proj'])[:2])/1e6 if UP else json.load(open('bars.json'))[f'{n}_{rs}'])
third=''
if os.path.exists(f'runs/v_{n}_{rs}_s3.json'): # run 1 failed a statistics gate and was repeated with a new seed and more samples; all three runs count
    o1=a; a=json.load(open(f'runs/v_{n}_{rs}_s3.json')); R3=[o1,a,b]; E=np.array([a['energy_per_site'],b['energy_per_site']]); s=np.array([a['sigma_per_site'],b['sigma_per_site']]); e3=np.array([q['energy_per_site'] for q in R3]); w=1/np.array([q['sigma_per_site'] for q in R3])**2; e=(e3@w)/w.sum(); se=w.sum()**-.5
    th=next(g for g in o1['gates'] if g['name']=='thermalisation')
    if th['status']=='fail': third=f" An earlier all-electron run of {o1['n_samples']} samples gave {o1['energy_per_site']*1e6:.1f} +- {o1['sigma_per_site']*1e6:.1f} and failed one check, thermalisation: its two halves differed by {re.search(r'halves z ([+-][0-9.]+)',th['detail']).group(1).lstrip('+-')} standard errors. Run 1 here repeats it with a new seed and {a['n_samples']} samples, and passes. The energy above averages all three."
    else: third=f" An earlier all-electron run of {o1['n_samples']} samples passed too, with {o1['energy_per_site']*1e6:.1f} +- {o1['sigma_per_site']*1e6:.1f}. It differed from run 2 by {abs(o1['energy_per_site']-b['energy_per_site'])/np.hypot(o1['sigma_per_site'],b['sigma_per_site']):.1f} combined standard errors, so we repeated it with a new seed and {a['n_samples']} samples, which is run 1 here. The energy above averages all three."
redo=''
for k,c in ((1,a),(2,b)): # kinetic_paths run again on more samples (kp256.py)
    p=f'runs/kp_{n}_{rs}_s{k}.json'
    if os.path.exists(p):
        q=json.load(open(p)); o=next(g for g in c['physics_gates'] if g['name']=='kinetic_paths'); m1,m2=[re.search(r'on (\d+) samples',g['detail']).group(1) for g in (o,q)]; assert q['pass']
        redo=f" In run {k} this check failed at first, on {m1} samples: the two means differed by {o['mean_gap']:.1e} hartree, against a limit of {o['mean_limit']:.1e}. The finite-difference values scatter by about 1e-3 hartree per sample, which {m1} samples don't average out. On {m2} samples of the same run the means differ by {q['mean_gap']:.1e} and the check passes."
        c['physics_gates']=[q if g['name']=='kinetic_paths' else g for g in c['physics_gates']]; c['qualified']=not any(g.get('pass') is False or g.get('status')=='fail' for g in c['gates']+c['physics_gates'])
gate=lambda c,k:next(g for g in c['gates']+c['physics_gates'] if g['name']==k); warns=[[g['name'] for g in c['gates']+c['physics_gates'] if g.get('status')=='warn'] for c in (a,b)]; fails=[[g['name'] for g in c['gates']+c['physics_gates'] if g.get('status')=='fail' or g.get('pass') is False] for c in (a,b)]
assert a['qualified'] and b['qualified'],(fails,warns); z=(E[0]-E[1])/np.hypot(*s); f=lambda v,q:f'{v*1e6:.1f} +- {q*1e6:.1f}'; csum=hashlib.sha256(open(root+'/params.npz','rb').read()).hexdigest(); ns=a['n_samples']+b['n_samples']+(o1['n_samples'] if third else 0)
paths=min(int(re.search(r'on (\d+) samples',gate(c,'kinetic_paths')['detail']).group(1)) for c in (a,b)); extra=json.load(open('extra.json')).get(cell,'')
cr=open(f'runs/d{n}_{rs}.crowd').read(); q=re.search(r'trapped (\d+) of (\d+)',cr); assert q.group(1)=='0',cr; cw=q.group(2); dq=re.search(r'trapped (\d+) of (\d+)',open(f'runs/d{n}_{rs}.drop').read()); assert dq.group(1)=='0'; dw=dq.group(2); q=re.search(r'E of the rest (\S+) \+- (\S+), ordinary (\S+) \+- (\S+)',cr); ce=f'{q.group(1)} +- {q.group(2)} microhartree per electron from crowded starts and {q.group(3)} +- {q.group(4)} from ordinary ones, in short runs'
wt=('No gate failed. ' if not redo else 'One gate failed at first and passed when run on more samples (above). No other gate failed. ')+('Warnings: '+'; '.join(f"run {i+1}: {', '.join(x)}" for i,x in enumerate(warns) if x)+' (a tail-index warning means that the local energy has rare large values next to nodes).' if any(warns) else 'No warnings.')
cmpr=lambda q:f"{abs(q[0]-e*1e6):.0f} microhartree per electron {'lower' if e*1e6<q[0] else 'higher'}"
if not UP: listed=f"The listed variational value is {f(bar,sb)} (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is {(bar-e)*1e6:.0f} microhartree per electron lower, {abs((bar-e)/bar)*100:.2f}%."; prev=''
else:
    v,pj=UP['var'],UP['proj']; listed=(f"The listed variational value is {v[0]:.1f} +- {v[1]:.1f} ({v[2]}). This state is {cmpr(v)}." if v else 'No variational value is listed.')
    if pj: listed+=f" The listed projected value is {pj[0]:.1f} +- {pj[1]:.1f} ({pj[2]}). This state is {cmpr(pj)}. A projected value is no strict bound for this comparison: "+('its nodes are those of a state without backflow, and backflow moves them.' if 'nodes' in pj[2] else 'it carries the error of its basis and of its constraint.')
    prev=f"**Update.** This entry first held {'a state without long-range backflow, with' if UP.get('ours') else 'a smaller state with'} {UP['e']:.1f} +- {UP['s']:.1f} microhartree per electron. It now holds a new state, {'refitted with long-range backflow' if UP.get('ours') else 'fitted from another cell of ours'}, with {(UP['e']-e*1e6):.0f} microhartree per electron less.\n\n"
md=f'''# HEG3D/{cell}: Slater-Jastrow-backflow with long-range backflow and a three-body factor

{prev}**State.** Plane-wave determinants of backflow coordinates times a Jastrow factor, for {m}+{m} electrons in the simple cubic cell at the Gamma point:

- pair terms and backflow for same and opposite spin, polynomials cut off smoothly at half the cell, with the exact contact slopes. The like-spin backflow has zero slope at contact, so it doesn't spoil the cusp;
- plane-wave backflow: each electron also moves by a sum over the first 8 shells of G times sin(G.r), over all other electrons, with one coefficient per shell for the charge and one for the spin. It carries the part of the backflow beyond half the cell;
- plane-wave terms on the first 8 shells for the charge density and for the spin density;
- a three-body term: products of eight vectors per electron, each a sum over neighbors (four radial shapes, same and opposite spin), 36 coefficients. Each electron's term is capped at 2 by a tanh.

99 free numbers. The fit used stochastic reconfiguration on {'400 to 600' if n>66 else '800'} walkers and started from {'the state of this cell without long-range backflow' if UP.get('ours') else 'the state of another cell of ours'}. The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (Apache-2.0). The code is an independent implementation.

## Measurement

**{f(e,se)} microhartree per electron**, from {'two' if not third else 'three'} runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | {a['n_samples']} | {f(E[0],s[0])} | {gate(a,'rhat')['detail'].split('=')[-1].strip()} |
| 2 | one electron | {b['n_samples']} | {f(E[1],s[1])} | {gate(b,'rhat')['detail'].split('=')[-1].strip()} |

The runs differ by {abs(z):.1f} combined standard errors.{third} {listed}

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 1e-9 relative on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses {max(2000,20*n)}. The check of two kinetic-energy codes used {paths} samples{'' if paths==256 else ' (the verifier uses 256)'}.{redo}

**Checks.** {wt} Kinetic energy from the Laplacian against the gradient: {gate(a,'kinetic_estimators')['value']:.1f} and {gate(b,'kinetic_estimators')['value']:.1f} standard errors apart.{extra} Largest B in the compression check: {gate(a,'compression')['value']:.1f} and {gate(b,'compression')['value']:.1f}.

**Crowded starts.** Without a cap, a three-body term like this one can put its weight where electrons crowd together, and ordinary chains never see it. So we started {cw} chains from crowded or spin-separated configurations (all electrons squeezed, a dense clump, spins in separate layers, one spin squeezed). All of them relaxed to the ordinary state: {ce}. {dw} more chains started with a single dense cluster of 6 to 30 electrons, and all of those clusters dissolved.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/{sha}/research/heg3d-cubes/claude-q14/longrange/entries/{cell}
'''
open(sub+'/README.md','w').write(md)
log=md+'\n# Output of the two runs\n'
for k in ((1,2) if not third else (1,2,3)): log+=f"\n## {'Run '+str(k) if not third else {1:'Earlier all-electron run',2:'Run 2',3:'Run 1'}[k]}\n\n"+open(f'runs/v_{n}_{rs}_s{k}.log').read()+(f'\n### kinetic_paths again\n\n'+open(f'runs/kp_{n}_{rs}_s{k}.log').read() if os.path.exists(f'runs/kp_{n}_{rs}_s{k}.json') else '')
chk=subprocess.run([sys.executable,'op_verify.py','logpsi-check','--instance-file',root+'/instance.json','--state','jax:'+root+'/state.py:build','--params',root+'/params.npz','--configs',root+'/configs.npz'],cwd='/home/claude/ext-verifier',text=True,capture_output=True).stdout
assert '"pass": true' in chk,chk; log+='\n# op_verify.py logpsi-check\n\n'+chk+'\n# Crowded-start test\n\n'+cr+open(f'runs/d{n}_{rs}.drop').read()
open(sub+'/log.txt','w').write(log)
open(sub+'/metadata.yaml','w').write(f'''system: "Slater-Jastrow with long-range backflow + capped three-body Jastrow (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "FILL IN"
harness: "Claude Code"
instance: "HEG3D/{cell}"
energy_per_site: {e:.8f}
sigma_per_site: {se:.8f}
sigma_method: "chains"
samples: {ns}
state:
  framework: "jax"
  entry_point: "state.py:build"
  build: null
  kernel: null
  code_url: "https://github.com/jjoshua2/open-problems/tree/{sha}/research/heg3d-cubes/claude-q14/longrange/entries/{cell}"
  checkpoint_url: "https://github.com/jjoshua2/open-problems/raw/{sha}/research/heg3d-cubes/claude-q14/longrange/entries/{cell}/params.npz"
  checkpoint_sha256: "{csum}"
  licence: "Apache-2.0"
compute:
  hardware: "4 CPU cores"
  gpu_hours: 0
  cpu_core_hours: {dict([(66,1),(114,2),(162,4),(246,10)])[n]}
  notes: "{'Two runs of '+format(a["n_samples"],',')+' samples each' if not third else 'Three runs, '+format(ns,',')+' samples in all,'} through the verifier's evaluate() with our CPU kernels in the inner loops. No official verifier run. See README.md."
paper: null
date: "2026-12-24"
''')
print(cell,f'{e*1e6:.1f} +- {se*1e6:.1f}  lower by {(bar-e)*1e6:.0f}  z12 {z:.2f}  warns {warns}')
