# python mkentry.py CELL NU:ND RS COMMIT : submission folder (README.md, metadata.yaml, log.txt) from the verifier-protocol runs and own samples
import sys,os,json,re,hashlib,glob,numpy as np
c,u,rs,commit=sys.argv[1:5]; n=tuple(int(v) for v in u.split(':')); N=sum(n); iid=f"fcc_{N}_P_{n[0]}_{n[1]}_{rs}"; src='entries/'+iid; b=json.load(open('bars.json')); bar=b[iid] if iid in b else b[iid[4:]]; 
bf=[l for l in open('/home/claude/open-problems/README.md') if l.startswith('| fcc cell, N = %d, rs = %s,'%(N,rs)) and 'best variational' in l and (f'N↑ = {n[0]}' in l or 'N↑' not in l)]; kind='SJB' if '(SJB)' in bf[0] else 'SJ'
R=[(json.load(open(f)),f) for f in sorted(glob.glob(f'runs/v_{c}_{rs}_s[12].json'))]; assert len(R)==2 and all(r['qualified'] for r,_ in R),'needs two qualified runs'
E=np.array([r['energy_per_site'] for r,_ in R]); s=np.array([r['sigma_per_site'] for r,_ in R]); w=1/s**2; e=(E*w).sum()/w.sum(); se=w.sum()**-.5; z=abs(E[0]-E[1])/np.hypot(*s)
own=[l for l in open(f'runs/s_h{c}_{rs}.log') if 'samples E' in l][-1]; m=re.search(r'(\d+) samples E (\S+) \+- (\S+)',own); cr=[l for l in open(f'runs/c_h{c}_{rs}.log') if 'crowded' in l][-1]; k=re.search(r'E of the rest (\S+) \+- (\S+)',cr); assert 'trapped 0 of 128' in cr
warn=[[g['name'] for g in r['gates']+r['physics_gates'] if g.get('status')=='warn'] for r,_ in R]; lc=open(src+'/logpsi-check.txt').read(); assert '"pass": true' in lc; dl=json.loads(lc)['max_abs_dlog_abs']
sha=hashlib.sha256(open(src+'/params.npz','rb').read()).hexdigest(); nk=1; z0=np.load(f'runs/h{c}_{rs}.npz'); free=z0['th'].shape[0]; day=os.environ.get('DAY') or __import__('datetime').date.today().isoformat()
D=f'submissions/HEG3D/{iid}/{day}_jjoshua2_capped-three-body-sjb'; O='out/'+D; os.makedirs(O,exist_ok=True); path=f'research/heg3d-fcc/claude-q15-checks-232-274/entries/{iid}'; base=f'https://github.com/jjoshua2/open-problems'
f=lambda x:f'{x:.8f}'; pol='unpolarized' if n[0]==n[1] else 'fully polarized' if n[1]==0 else f'{n[0]} up, {n[1]} down'; ex='' if n[1] else ' Terms between opposite spins and the spin density waves drop out here.'
it=int(z0['k']); W=len(z0['X'])
def tail(f):
    z=np.load(f); q=1e6/N; Kl=np.concatenate(z['s_tl'],1)*q; Kg=np.concatenate(z['s_tg'],1)*q; off=np.median(Kg); k=Kg-off; tc=np.quantile(k,.99); m=k<tc; d=(Kl-off-np.where(m,k,0)-3*tc*(~m)).mean(1); r=(Kl-Kg).mean(1); return d.mean(),d.std(ddof=1)/len(d)**.5,r.mean(),r.std(ddof=1)/len(r)**.5
KT=[tail(p+'.ck.npz') for _,p in R]; rh=[re.search(r'= ([\d.]+)',[g['detail'] for g in r['gates'] if g['name']=='rhat'][0])[1] for r,_ in R]
KC=json.load(open('runs/kcheck.json'))[f'{c}_{rs}']
KP=int(re.search(r'on (\d+) samples',[g['detail'] for g in R[0][0]['physics_gates'] if g['name']=='kinetic_paths'][0])[1]); CH=round(2+sum(r['wall_s'] for r,_ in R)*2.5/3600)
NOTE={('232','40'):' The first run was started over once with the same seed, because an earlier version of the sampler was not exact enough. Its first 12,288 samples match those of the double precision sampler bit for bit.',('274','80'):' The first run was started over once during burn-in with the same seed, because an earlier version of the sampler was not exact enough.'}.get((c,rs),'')
import heg; _A,_,_=heg.cell('fcc',1,1.); _G,_e=heg.halfset(_A); PK=json.load(open('picks.json')); os_=[]
for nm,mq in zip(('up','down'),n):
    if mq and _e[(mq-1)//2-1]>=_e[(mq-1)//2]: q=len(PK[str(mq)]); assert q==(mq-1)//2-int((_e<_e[(mq-1)//2]).sum()); os_.append(f"{mq} {nm} electrons leave the last shell open: {q} of its {int((_e==_e[(mq-1)//2]).sum())} ±k pairs are filled")
OS=('The '+', and the '.join(os_)+'. We took the pairs with the lowest exchange energy.\n\n') if os_ else ''
XT=''; RE=[r['values']['e_rhat'] for r,_ in R]
if os.path.exists(f'runs/x_h{c}_{rs}.log'):
    xl=re.findall(r'(\d+) samples E (\S+) \+- (\S+) .*?Klap-Kgrad (\S+) \+- (\S+)',open(f'runs/x_h{c}_{rs}.log').read())[-1]; XT=(f"- The first run settled slowly. Mean log|psi| rose by about 2 over its first quarter and then levelled off, while the energy stayed flat. The slow part is the spin density at the longest wavelength. The second run shows no such drift. {int(xl[0]):,} more samples, drawn with gradient-guided moves from random starts, level off at the same log|psi| and give {float(xl[1])/1e6:.8f} ± {float(xl[2])/1e6:.8f}.\n" if (c,rs)==('178','100') else None) or f"- One run's kinetic check warned, so {int(xl[0]):,} more samples were drawn with gradient-guided moves. There the two kinetic energies differ by {xl[3]} ± {xl[4]}, and the energy is {float(xl[1])/1e6:.8f} ± {float(xl[2])/1e6:.8f}.\n"
for r,_ in R:
    for g in r['gates']:
        if g['name']=='thermalisation' and g.get('status')=='warn': q=re.search(r'Geweke z (\S+), halves z (\S+), MSER cut (\S+)% \(z (\S+)\)',g['detail']); XT+=f"- The thermalisation warning of seed {r['seed']}: the verifier's test would drop the first {q[3]}% of the run. The mean energy of that part differs from the rest by {abs(float(q[4]))} standard errors, so nothing was dropped. The first and second halves differ by {q[2].lstrip('+-')} standard errors.\n"
for r,_ in R:
    for g in r['gates']:
        if g['name']=='tails' and g.get('status')=='warn': o=[re.search(r'tail index ([\d.]+)',h['detail'])[1] for x,_ in R if x is not r for h in x['gates'] if h['name']=='tails'][0]; XT+=f"- The tails warning of seed {r['seed']}: the local energy has a Hill tail index of {re.search(r'tail index ([0-9.]+)',g['detail'])[1]}. The verifier warns below 3, and the error bar would be unreliable below 2. The other run has {o}.\n"
wtxt='; '.join(f"seed {r['seed']}: {', '.join(x) if x else 'none'}" for (r,_),x in zip(R,warn))
open(O+'/README.md','w').write(f'''# Capped three-body Slater-Jastrow-backflow state on HEG3D/{iid}

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy {f(e)} ± {f(se)} hartree per electron, {N} electrons ({pol}), rs {rs}, primitive fcc cell, Gamma point.
The value to beat is {bar[0]:.7f}({round(bar[1]*1e7)}), VMC ({kind}) of Azadi and Drummond (2022), so this is {(bar[0]-e)*1e6:.1f} microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

{OS}Backflow between equal spins has zero slope at contact.{ex} {free} free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, {it} steps of {W} samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

The verifier's `evaluate()` (v1.14.3) with its own statistics and gates. **The sampling ran in our own C++ kernels, and the unmodified verifier was not run**, because its JAX path is too slow on our CPU at this size. The kernels make the same Metropolis moves and compute the local energy. A move is decided with single precision determinants, and again in double precision whenever the decision is closer than 0.02 in log|psi|^2. Test chains came out identical to double precision throughout. The state gates used the JAX state in this entry. The `kinetic_paths` gate compared {KP} samples, where the verifier takes 256.

The seeds were drawn at random before each run, and these are the only two runs of this state.{NOTE}

| run | moves | samples | energy per electron | status | warnings |
|---|---|---:|---|---|---|
'''+''.join(f"| seed {r['seed']} | {'all electrons' if r['moves']=='all' else 'one electron'} | {r['n_samples']:,} | {f(r['energy_per_site'])} ± {f(r['sigma_per_site'])} | {'qualified' if r['qualified'] else 'not qualified'} | {', '.join(x) if x else 'none'} |\n" for (r,_),x in zip(R,warn))+f'''
Combined by inverse variance. The runs differ by {z:.1f} combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference {dl:.0e}).
- On two random and two equilibrated configurations of this state, our log|psi| agrees with the verifier's to a relative {KC[0]}, and our local energy agrees with the one it gets from its reverse-mode Laplacian to {KC[1]} microhartree per electron.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to {float(k[1])/1e6:.8f} ± {float(k[2])/1e6:.8f}.
- Separate fresh samples with gradient-guided moves: {float(m[2])/1e6:.8f} ± {float(m[3])/1e6:.8f} ({int(m[1]):,} samples).
- The two kinetic energies differ by {KT[0][2]:.1f} ± {KT[0][3]:.1f} and {KT[1][2]:.1f} ± {KT[1][3]:.1f} microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are {KT[0][0]:.1f} ± {KT[0][1]:.1f} and {KT[1][0]:.1f} ± {KT[1][1]:.1f}. The energy uses the other form.
{XT}- Largest split R-hat: {rh[0]} and {rh[1]} (the verifier warns above 1.01). This is the larger of the values for the energy and for log|psi|. For the energy alone it is {RE[0]:.4f} and {RE[1]:.4f}.
- Not run: the unmodified `op_verify.py score`.

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.
''')
open(O+'/metadata.yaml','w').write(f'''system: "Capped three-body Slater-Jastrow-backflow (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude"
harness: "Claude Code"
instance: "HEG3D/{iid}"
energy_per_site: {f(e)}
sigma_per_site: {f(se)}
sigma_method: "chains"
samples: {sum(r['n_samples'] for r,_ in R)}
state:
  framework: "jax"
  entry_point: "state.py:build"
  build: null
  kernel: null
  code_url: "{base}/tree/{commit}/{path}"
  checkpoint_url: "{base}/raw/{commit}/{path}/params.npz"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {CH}
  notes: "Rough estimate for the last fit and the two measurements. Earlier fits it started from are not counted."
paper: null
date: "{day}"
''')
L=lambda f:open(f).read()
with open(O+'/log.txt','w') as h:
    h.write('== op_verify.py logpsi-check\n'+lc+'\n')
    for r,p in R: h.write(f"\n== verifier evaluate(), seed {r['seed']}, inner loops in our C++ kernels\n"+'\n'.join(l for l in L(p[:-5]+'.log').splitlines() if l.strip() and 'Warning' not in l)+'\n')
    h.write('\n== fresh samples, energies in microhartree per electron\n'+own+'\n== crowded starts, energies in microhartree per electron\n'+cr)
print(iid,f(e),f(se),'below bar',round((bar[0]-e)*1e6,1),'agreement',round(z,2),'warnings',wtxt)
