# python pentry.py RS [CODE_SHA] [PREV_E PREV_S] : entry folder (code side) and submission folder of the 66-electron pair-motion states from out/v_RS_s1.json, _s2.json, out/crowd_RS.log. PREV: the state that the open entry holds
import re,sys,json,os,shutil,hashlib,numpy as np,subprocess
rs=sys.argv[1]; sha=sys.argv[2] if len(sys.argv)>2 else 'PIN_SHA'; n,m,cell=66,33,f'sc_66_P_33_33_{rs}'; H='/home/claude/pa3'; B='/home/claude/q14b/research/heg3d-cubes/claude-q14/pair-motion'; root=f'{B}/entries/{cell}'; sub=f'/home/claude/q14c/sub_p/{cell}'; os.makedirs(sub,exist_ok=True); os.makedirs(root,exist_ok=True)
sys.path[:0]=[H+'/qmbl-heg3d-pair-amplitude']; import state,jax; jax.config.update('jax_enable_x64',True)
shutil.copy(H+'/qmbl-heg3d-pair-amplitude/state.py',root); shutil.copy(f'{H}/qmbl-heg3d-pair-amplitude/weights/{cell}/params.npz',root); shutil.copy(f'{H}/out/state_sc_33_{rs}.txt',root+'/params.txt')
for f in ('pvscore.py','pcrowd.py','pentry.py'): shutil.copy(f'{H}/{f}',B)
shutil.copy(H+'/research/gas-pair-amplitude/engine/vkern.cpp',B)
inst=json.load(open(f'/home/claude/q14b/research/heg3d-cubes/claude-q14/longrange/entries/{cell}/instance.json')); json.dump(inst,open(root+'/instance.json','w'),indent=1); par=dict(np.load(root+'/params.npz')); num=sum(1 for l in open(root+'/params.txt') if l[0]!='#')
a,b=[json.load(open(f'{H}/out/v_{rs}_s{k}.json')) for k in (1,2)]; z=np.load(f'{H}/out/v_{rs}_s1.json.ck.npz'); x=z['x'][:16]
if not os.path.exists(root+'/configs.npz'): # reference values from the C++ engine
    L=(4*np.pi*n/3)**(1/3); o=subprocess.run([H+'/research/gas-pair-amplitude/engine/value','sc','33','33',rs,'67','67','34','34','8','10',root+'/params.txt'],input='\n'.join(' '.join('%.17g'%v for v in r) for r in x/float(rs)),capture_output=True,text=True).stdout.split(); o=np.array(o,float).reshape(-1,4); np.savez(root+'/configs.npz',x=x,logpsi=o[:,0]+1j*np.pi*(o[:,1]<0))
E=np.array([a['energy_per_site'],b['energy_per_site']]); s=np.array([a['sigma_per_site'],b['sigma_per_site']]); w=1/s**2; e=(E@w)/w.sum(); se=w.sum()**-.5; UP=json.load(open('/home/claude/q14c/upd.json'))[f'66_{rs}']; pe,ps=(float(sys.argv[3]),float(sys.argv[4])) if len(sys.argv)>4 else (UP['e'],UP['s'])
gate=lambda c,k:next(g for g in c['gates']+c['physics_gates'] if g['name']==k); G=lambda c:c['gates']+c['physics_gates']; warns=[[g['name'] for g in G(c) if g.get('status')=='warn'] for c in (a,b)]; fails=[[g['name'] for g in G(c) if g.get('status')=='fail' or g.get('pass') is False] for c in (a,b)]
assert a['qualified'] and b['qualified'],(fails,warns); d=(E[0]-E[1])/np.hypot(*s); f=lambda v,q:f'{v*1e6:.1f} +- {q*1e6:.1f}'; csum=hashlib.sha256(open(root+'/params.npz','rb').read()).hexdigest(); ns=a['n_samples']+b['n_samples']; paths=[re.search(r'on (\d+) samples',gate(c,'kinetic_paths')['detail']).group(1) for c in (a,b)]
cr='\n'.join(l for l in open(f'{H}/out/crowd_{rs}.log').read().split('\n') if not l.startswith('E1224')); q=re.search(r'trapped (\d+) of (\d+), by kind .* \| E crowded (\S+) \+- (\S+), ordinary (\S+) \+- (\S+)',cr); assert q.group(1)=='0',cr
cmpr=lambda q:f"{abs(q[0]-e*1e6):.0f} microhartree per electron {'lower' if e*1e6<q[0] else 'higher'}"; v,pj=UP['var'],UP['proj']; listed=(f"The listed variational value is {v[0]:.1f} +- {v[1]:.1f} ({v[2]}). This state is {cmpr(v)}." if v else 'No variational value is listed.')
if pj: listed+=f" The listed projected value is {pj[0]:.1f} +- {pj[1]:.1f} ({pj[2]}). This state is {cmpr(pj)}. A projected value is no strict bound for this comparison: its nodes are those of a state without backflow, and backflow moves them."
if rs=='1': o=(570957.1,17.7); listed+=f" Another open entry for this cell (pull request 206, scidis) states {o[0]:.1f} +- {o[1]:.1f}. This state is {cmpr(o)}."
K=[[float(v) for v in re.search(r'log psi (\S+) vs mean .* (\S+) \(diff',gate(c,'kinetic_estimators')['detail']).groups()] for c in (a,b)]
ke=''
if max(abs(gate(c,'kinetic_estimators')['value']) for c in (a,b))>3: ke=f" The gradient estimate is the noisy one, because it has rare large values next to nodes: it gave {K[0][1]:.2f} and {K[1][1]:.2f} hartree for the whole cell in the two runs, and the Laplacian, which enters the energy, gave {K[0][0]:.2f} and {K[1][0]:.2f}."
wt='No gate failed. '+('Warnings: '+'; '.join(f"run {i+1}: {', '.join(y)}" for i,y in enumerate(warns) if y)+' (a tail-index warning means that the local energy has rare large values next to nodes).' if any(warns) else 'No warnings.')
U='https://github.com/jjoshua2/open-problems'; P='research/heg3d-cubes/claude-q14/pair-motion'
md=f'''# HEG3D/{cell}: pair amplitude to second order, with correlated pair motion

**Update.** This entry first held a Slater-Jastrow-backflow state with {pe:.1f} +- {ps:.1f} microhartree per electron. It now holds a new kind of state, with {pe-e*1e6:.0f} microhartree per electron less.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, and order 2 has two terms: d d' is the correlated motion of two electrons, d^2 + d'^2 is a second-order backflow. The usual states lack these two second-order terms, and in the dense gas they are what is missing most.

**State.** psi = exp(U) det_up det_down (1 + P), for {m}+{m} electrons in the simple cubic cell at the Gamma point:

- U: contact terms with the exact slopes, pair functions as sums of plane waves, and three-electron terms (products of neighbor sums). Their total W enters as c N tanh(W / (c N)) with c = 0.2, so it can't grow without limit in a crowd;
- orbital k of electron i: exp(i k.X_i - k.Z_i.k), with the backflow coordinate X_i and its second-order tensor Z_i, both sums of plane waves;
- P: correlated motion of all pairs, a sum over i < j of tau(r_ij) d_a d_b acting on the determinants, plus lifts: two electrons of opposite spin go from inside the Fermi sea to orbitals outside, with one number per class of lifts.

Like and unlike spins have their own numbers, {num} in all. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Where the numbers come from.** Not from training them one by one. Ring theory gives all of them. A law that we fitted to cells of 14 to 54 electrons corrects them with about 40 smooth factors that grow like the square root of rs. Then one step in those 40 factors, from forces sampled in this cell, gives the final values.

## Measurement

**{f(e,se)} microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | {a['n_samples']} | {f(E[0],s[0])} | {gate(a,'rhat')['detail'].split('=')[-1].strip()} |
| 2 | one electron | {b['n_samples']} | {f(E[1],s[1])} | {gate(b,'rhat')['detail'].split('=')[-1].strip()} |

The runs differ by {abs(d):.1f} combined standard errors. {listed}

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 3e-9 hartree per electron on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 2000. The check of two kinetic-energy codes used {min(map(int,paths))} samples{'' if min(map(int,paths))==256 else ' (the verifier uses 256)'}.

**Checks.** {wt} Kinetic energy from the Laplacian against the gradient: {gate(a,'kinetic_estimators')['value']:.1f} and {gate(b,'kinetic_estimators')['value']:.1f} standard errors apart.{ke} Largest B in the compression check: {gate(a,'compression')['value']:.1f} and {gate(b,'compression')['value']:.1f}.

**Crowded starts.** Without a cap, three-electron terms can put weight where electrons crowd together, and ordinary chains never see it. So we started {q.group(2)} chains from crowded or spin-separated configurations (all electrons squeezed, half of them in a clump, spins in separate layers, one spin squeezed, a dense cluster of 6 to 30 electrons). All of them relaxed to the ordinary state: {q.group(3)} +- {q.group(4)} microhartree per electron from crowded starts and {q.group(5)} +- {q.group(6)} from ordinary ones, in short runs.

## AI involvement

AI systems found the terms, wrote the code, made and measured the state, and wrote this text. A person approved the submission.

Code and weights: {U}/tree/{sha}/{P}/entries/{cell}. The theory, the law and the C++ engine are in `research/gas-pair-amplitude` on the branch `claude/project-thread-lvyxf2` of the same repository (commit {'2bcc135f, with `law_spin.txt`' if rs=='5' else 'bb15805b'}).
'''
open(sub+'/README.md','w').write(md); log=md+'\n# Output of the two runs\n'
for k in (1,2): log+=f"\n## Run {k}\n\n"+'\n'.join(l for l in open(f'{H}/out/v_{rs}_s{k}.log').read().split('\n') if not l.startswith('E1224'))
chk=subprocess.run([sys.executable,'op_verify.py','logpsi-check','--instance-file',root+'/instance.json','--state','jax:'+root+'/state.py:build','--params',root+'/params.npz','--configs',root+'/configs.npz'],cwd='/home/claude/ext-verifier',text=True,capture_output=True); assert '"pass": true' in chk.stdout,chk.stdout+chk.stderr[-1500:]
log+='\n# op_verify.py logpsi-check\n\n'+chk.stdout+'\n# Crowded-start test\n\n'+cr; open(sub+'/log.txt','w').write(log)
open(sub+'/metadata.yaml','w').write(f'''system: "Pair amplitude to second order with lifted pairs (Claude Code)"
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
  code_url: "{U}/tree/{sha}/{P}/entries/{cell}"
  checkpoint_url: "{U}/raw/{sha}/{P}/entries/{cell}/params.npz"
  checkpoint_sha256: "{csum}"
  licence: "Apache-2.0"
compute:
  hardware: "4 CPU cores"
  gpu_hours: 0
  cpu_core_hours: 1
  notes: "Two runs of {a['n_samples']:,} samples each through the verifier's evaluate() with our CPU kernels in the inner loops. No official verifier run. See README.md."
paper: null
date: "{__import__('datetime').date.today()}"
''')
print(cell,f(e,se),'lower than the open entry by %.1f'%(pe-e*1e6),'z12 %.2f'%d,'warns',warns)
