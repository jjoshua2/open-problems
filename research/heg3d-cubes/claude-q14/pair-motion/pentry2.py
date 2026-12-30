# python pentry2.py N RS [CODE_SHA] : new entries of the pair-motion states without a step in the cell, 162 electrons at rs 1 and 114 at rs 2, from out/vN_RS_s1.json, _s2.json, out/crowd_N.log, out/fx_N_RS.{npz,json} (pfix.py and compare-evaluators)
import re,sys,json,os,shutil,hashlib,numpy as np,subprocess,datetime
n,rs=int(sys.argv[1]),sys.argv[2]; sha=sys.argv[3] if len(sys.argv)>3 else 'PIN_SHA'; m=n//2; cell=f'sc_{n}_P_{m}_{m}_{rs}'; H='/home/claude/pa3'; B='/home/claude/q14b/research/heg3d-cubes/claude-q14/pair-motion'; root=f'{B}/entries/{cell}'
OLD={(162,'1'):(273,555085.4,14.0,'a Slater-Jastrow-backflow state with a capped three-body factor'),(114,'2'):(124,4432.0,7.2,'a Slater-Jastrow-backflow state with plane-wave backflow'),(114,'0.5'):(125,3484933.0,26.2,'a Slater-Jastrow-backflow state with plane-wave backflow'),(114,'1'):(271,599390.7,16.3,'a Slater-Jastrow-backflow state with plane-wave backflow')}[n,rs]
LIST={(162,'1'):(558100.,200.,'best listed variational value','Kwon, Ceperley and Martin, 1998, Slater-Jastrow'),(114,'2'):(4870.,60.,'best listed value, a projected one','phaseless auxiliary-field Monte Carlo, Lee et al., 2019'),(114,'0.5'):(3484530.,80.,'best listed value, a projected one','phaseless auxiliary-field Monte Carlo, Lee et al., 2019'),(114,'1'):(603950.,250.,'best listed variational value','Kwon, Ceperley and Martin, 1998, Slater-Jastrow')}[n,rs]
R={162:'122 122 50 50 15 17',114:'97 97 40 40 12 14'}[n].split(); burn=max(2000,20*n)
CH={162:50,114:16}[n]; date=datetime.datetime.now(datetime.timezone.utc).date().isoformat(); sub=f'{H}/sub/submissions/HEG3D/{cell}/{date}_jjoshua2_pair-amplitude-law'; os.makedirs(sub,exist_ok=True); os.makedirs(root,exist_ok=True)
shutil.copy(H+'/qmbl-heg3d-pair-amplitude/state.py',root); shutil.copy(f'{H}/qmbl-heg3d-pair-amplitude/weights/{cell}/params.npz',root); shutil.copy(f'{H}/out/state_sc_{m}_{rs}.txt',root+'/params.txt')
for f in ('pvscore.py','pcrowd.py','pentry2.py','pfix.py'): shutil.copy(f'{H}/{f}',B)
fx=np.load(f'{H}/out/fx_{n}_{rs}.npz'); FC=json.load(open(f'{H}/out/fx_{n}_{rs}.json')); np.savez(root+'/configs.npz',x=fx['x'][:16],logpsi=fx['logpsi'][:16]); shutil.copy(f'{H}/out/fx_{n}_{rs}.json',root+'/compare-evaluators.json'); shutil.copy(f'{H}/out/fx_{n}_{rs}.npz',root+'/compare-rows.npz')
for k in (1,2): shutil.copy(f'{H}/out/v{n}_{rs}_s{k}.json',f'{root}/run{k}.json')
inst=dict(model='HEG3D',lattice='sc',n_sites=n,boundary='P',params=dict(N_up=m,N_dn=m,rs=float(rs) if "." in rs else int(rs),twist='Gamma'),instance_id='HEG3D/'+cell,rows=[]); json.dump(inst,open(root+'/instance.json','w'),indent=1); num=sum(1 for l in open(root+'/params.txt') if l[0]!='#')
a,b=[json.load(open(f'{H}/out/v{n}_{rs}_s{k}.json')) for k in (1,2)]
E=np.array([a['energy_per_site'],b['energy_per_site']]); s=np.array([a['sigma_per_site'],b['sigma_per_site']]); w=1/s**2; e=(E@w)/w.sum(); se=w.sum()**-.5
G=lambda c:c['gates']+c['physics_gates']; gate=lambda c,k:next(g for g in G(c) if g['name']==k); warns=[[g['name'] for g in G(c) if g.get('status')=='warn'] for c in (a,b)]; fails=[[g['name'] for g in G(c) if g.get('status')=='fail' or g.get('pass') is False] for c in (a,b)]
assert a['qualified'] and b['qualified'],(fails,warns); d=(E[0]-E[1])/np.hypot(*s); assert abs(d)<=2.5,d; f=lambda v,q:f'{v*1e6:.1f} +- {q*1e6:.1f}'; csum=hashlib.sha256(open(root+'/params.npz','rb').read()).hexdigest(); ns=a['n_samples']+b['n_samples']; paths=[int(re.search(r'on (\d+) samples',gate(c,'kinetic_paths')['detail']).group(1)) for c in (a,b)]
low=OLD[1]-e*1e6; assert low>max(50,5*np.hypot(OLD[2],se*1e6)),low
cr='\n'.join(l for l in open(f'{H}/out/crowd_{n}{dict([('1','1'),('0.5','05')]).get(rs,'') if n==114 else ''}.log').read().split('\n') if not re.match('E1[23]',l)); q=re.search(r'trapped (\d+) of (\d+), by kind .* \| E crowded (\S+) \+- (\S+), ordinary (\S+) \+- (\S+)',cr); assert q.group(1)=='0',cr
K=[[float(v) for v in re.search(r'log psi (\S+) vs mean .* (\S+) \(diff',gate(c,'kinetic_estimators')['detail']).groups()] for c in (a,b)]
ke=f" The gradient estimate is the noisy one, because it has rare large values next to nodes: {K[0][1]:.2f} and {K[1][1]:.2f} hartree for the whole cell in the two runs, against {K[0][0]:.2f} and {K[1][0]:.2f} from the Laplacian, which enters the energy." if max(abs(gate(c,'kinetic_estimators')['value']) for c in (a,b))>3 else ''
WM=dict(rhat='rhat: the chains mix more slowly than the strictest limit.',modes='modes: some chains stood for a while at a higher log|psi| than the others.',tails='tails: the local energy has rare large values next to nodes.')
wt='Both runs qualified. '+('Warnings: '+'; '.join(f"run {i+1}: {', '.join(y)}" for i,y in enumerate(warns) if y)+'. '+' '.join(v for k,v in WM.items() if any(k in y for y in warns)) if any(warns) else 'No warnings.')
C=FC['checks']; bad=sorted({j for c in C.values() for j in c.get('failed_indices',[])}); L=fx['logpsi'].real
from_ok=f"Tolerances: 1e-6 for log|psi|, 1e-8 relative for the energies."
NM=dict(log_abs='log|psi|',phase='the sign',kinetic='the kinetic energy from the Laplacian',t_grad='the kinetic energy from the gradient, which does not enter the energy,',eloc='the local energy')
cmp=(f"On all 20 rows log|psi|, the sign, both kinetic energies and the local energy agree. {from_ok}" if not bad else f"log|psi|, the sign, both kinetic energies and the local energy agree on {20-len(bad)} of the 20 rows. {from_ok} {'The exception is a crowded row' if len(bad)==1 else 'The exceptions are crowded rows'}: "+'; '.join(f"{NM[k]} is off by up to {c['worst_failure']['abs_error']:.1g} hartree" if k in('kinetic','t_grad','eloc') else f"{NM[k]} is off by up to {c['worst_failure']['abs_error']:.1g}" for k,c in C.items() if c['failed_count'])+f". {'Its' if len(bad)==1 else 'Their'} log|psi| is {' and '.join(f'{L[j]:.0f}' for j in bad)}, against at least {L[:16].min():.0f} in the samples, so {'it carries' if len(bad)==1 else 'they carry'} no weight.")
assert all(j>=16 for j in bad),bad
listed=f"{'The only listed value is a projected one,' if (n,rs) in ((114,'2'),(114,'0.5')) else 'The '+LIST[2]+' is'} {LIST[0]:.0f} +- {LIST[1]:.0f} ({LIST[3]}). This state is {LIST[0]-e*1e6:.0f} microhartree per electron lower."
if (n,rs)==(114,'1'): listed+=f" The listed projected value, 598770 +- 60 (phaseless auxiliary-field Monte Carlo, Lee et al., 2019), is {abs(e*1e6-598770):.0f} {'lower' if e*1e6>598770 else 'higher'} than this state, {abs(e*1e6-598770)/np.hypot(60,se*1e6):.1f} combined standard errors. A projected value is no strict bound for this comparison."
if (n,rs) in ((114,'2'),(114,'0.5')): listed+=" A projected value is no strict bound for this comparison."
U='https://github.com/jjoshua2/open-problems'; P='research/heg3d-cubes/claude-q14/pair-motion'; q0=f'https://github.com/quantum-many-body-leaderboard/open-problems/pull/{OLD[0]}'
md=f'''# HEG3D/{cell}: pair amplitude to second order, with correlated pair motion

**New entry, not an update.** Our open entry [#{OLD[0]}]({q0}) for this cell holds {OLD[3]}, at {OLD[1]:.1f} +- {OLD[2]:.1f} microhartree per electron. The state here is another kind and {low:.0f} lower. That entry is not changed.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, and order 2 has two terms: d d' is the correlated motion of two electrons, d^2 + d'^2 is a second-order backflow. The usual states lack these two second-order terms, and in the dense gas they are what is missing most.

**State.** psi = exp(U) det_up det_down (1 + P), for {m}+{m} electrons in the simple cubic cell at the Gamma point:

- U: contact terms with the exact slopes, pair functions as sums of plane waves, and three-electron terms (products of neighbor sums). Their total W enters as c N tanh(W / (c N)) with c = 0.2, so it can't grow without limit in a crowd;
- orbital k of electron i: exp(i k.X_i - k.Z_i.k), with the backflow coordinate X_i and its second-order tensor Z_i, both sums of plane waves;
- P: correlated motion of all pairs, a sum over i < j of tau(r_ij) d_a d_b acting on the determinants, plus lifts: two electrons of opposite spin go from inside the Fermi sea to orbitals outside, with one number per class of lifts.

Like and unlike spins have their own numbers, {num} in all. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Where the numbers come from.** Nothing was trained in this cell. Ring theory gives all the numbers. A law that we fitted to cells of 14 to 54 electrons corrects them with about 40 smooth factors that grow like the square root of rs. No sample of this cell was used before the two runs below.

## Measurement

**{f(e,se)} microhartree per electron**, from two accelerated runs with new seeds, one with each of the verifier's two samplers:

| run | moves | seed | samples | energy | split R-hat |
|---|---|---:|---:|---:|---:|
| 1 | all electrons | {a['seed']} | {a['n_samples']} | {f(E[0],s[0])} | {gate(a,'rhat')['detail'].split('=')[-1].strip()} |
| 2 | one electron | {b['seed']} | {b['n_samples']} | {f(E[1],s[1])} | {gate(b,'rhat')['detail'].split('=')[-1].strip()} |

The runs differ by {abs(d):.1f} combined standard errors. {listed}

**How it was measured.** These are not runs of the unmodified verifier, and QMBL has not measured this state. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Three settings are smaller than the verifier's: each run took {a['n_samples']:,} samples instead of 65,536, run 2 was warmed up for 60 sweeps instead of {burn}, and the check of two kinetic-energy codes used {min(paths)} samples instead of 256. The packaged state has not been timed on a GPU.

**Our code against the packaged state.** The research verifier of our fork (2.10.0, `compare-evaluators`) compared both on 16 samples of the two runs and 4 crowded configurations. {cmp}

**Checks.** {wt} Kinetic energy from the Laplacian against the gradient: {gate(a,'kinetic_estimators')['value']:.1f} and {gate(b,'kinetic_estimators')['value']:.1f} standard errors apart.{ke} Largest B in the compression check: {gate(a,'compression')['value']:.1f} and {gate(b,'compression')['value']:.1f}.

**Crowded starts.** Without a cap, three-electron terms can put weight where electrons crowd together, and ordinary chains never see it. So we started {q.group(2)} chains from crowded or spin-separated configurations (all electrons squeezed, half of them in a clump, spins in separate layers, one spin squeezed, a dense cluster of 6 to 30 electrons). All of them relaxed to the ordinary state: {q.group(3)} +- {q.group(4)} microhartree per electron from crowded starts and {q.group(5)} +- {q.group(6)} from ordinary ones, in short runs.

## AI involvement

AI systems found the terms, wrote the code, made and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights, both score files and the comparison: {U}/tree/{sha}/{P}/entries/{cell}. The theory, the law and the C++ engine are in `research/gas-pair-amplitude` on the branch `claude/project-thread-lvyxf2` of the same repository (commit bb15805b).
'''
open(sub+'/README.md','w').write(md); log=md+'\n# Output of the two runs\n'
for k in (1,2): log+=f"\n## Run {k}\n\n"+'\n'.join(l for l in open(f'{H}/out/v{n}_{rs}_s{k}.log').read().split('\n') if not re.match('E1[23]',l))
chk=subprocess.run([sys.executable,'op_verify.py','logpsi-check','--instance-file',root+'/instance.json','--state','jax:'+root+'/state.py:build','--params',root+'/params.npz','--configs',root+'/configs.npz'],cwd='/home/claude/ext-verifier',text=True,capture_output=True); assert '"pass": true' in chk.stdout,chk.stdout+chk.stderr[-1500:]
log+='\n# op_verify.py logpsi-check\n\n'+chk.stdout+'\n# Crowded-start test\n\n'+cr; open(sub+'/log.txt','w').write(log)
open(sub+'/metadata.yaml','w').write(f'''system: "Pair amplitude to second order with lifted pairs (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude"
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
  notes: "The state needs no training. Its two accelerated runs of {a['n_samples']:,} samples each took about {CH} core-hours more. See README.md."
paper: null
date: "{date}"
''')
print(cell,f(e,se),'lower than #%d by %.1f'%(OLD[0],low),'z12 %.2f'%d,'warns',warns,'bad rows',bad,sub)
