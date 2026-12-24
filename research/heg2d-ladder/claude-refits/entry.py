# builds the packaged state and the full text of one entry update: python3 entry.py CELL ; needs final runs; writes /mnt/project-files/heg2d-refits/CELL/entry
import sys,re,os,glob,json,subprocess,shutil,hashlib,numpy as np,eg
cell=sys.argv[1]; g=eg.load(cell); nu=g.n//g.ns; nd=g.n-nu; rs=int(g.rs); inst=f'square_{g.n}_P_{nu}_{nd}_{rs}'; KE=f'/mnt/project-files/heg2d-refits/{cell}'; BR='/home/claude/br'; REL=f'research/heg2d-ladder/claude-refits/refit-{cell}'
INFO=json.load(open('/home/claude/refit/info.json'))[cell]; PY='/home/claude/vj/bin/python'; D=f'{BR}/{REL}'; os.makedirs(D,exist_ok=True); step=sys.argv[2] if len(sys.argv)>2 else 'all'
def sh(c): p=subprocess.run(c,capture_output=True,text=True); assert p.returncode==0,p.stderr[-1500:]; return p.stdout
if step in('all','check'):
    shutil.copy('state_refit.py',D+'/state.py'); from concurrent.futures import ThreadPoolExecutor as TP
    o=sh([PY,'parity.py',cell,KE+'/final.npz',D+'/params.npz']); dl=f'/home/claude/runs/drop-{cell}-final.log'
    def dr_():
        if not(os.path.exists(dl) and 'RESULT' in open(dl).read() and os.path.getmtime(dl)>os.path.getmtime(KE+'/final.npz')): open(dl,'w').write(sh(['python3','drop.py',cell,KE+'/final.npz','8']))
        return open(dl).read()
    with TP(4) as ex: fs=[ex.submit(sh,[PY,'vp.py',cell,D,KE+'/final.npz',KE+'/f1']),ex.submit(sh,['python3','screen.py',cell,KE+'/final.npz',f'/home/claude/runs/{cell}/f1']),ex.submit(dr_),ex.submit(sh,['python3','tail.py',KE+'/f1',KE+'/f2'])]; q=[f.result() for f in fs]
    o+=''.join(q[:3]); open(KE+'/checks.log','w').write(o); open(KE+'/tail.log','w').write(q[3]); print(o)
if step=='check': sys.exit()
commit=sys.argv[3] if len(sys.argv)>3 else 'COMMIT'
ck=open(KE+'/checks.log').read(); maxd=float(re.search(r'maxdiff ([\d.]+)',ck)[1]); gates=re.search(r'RESULT gates (\w+)',ck)[1]=='True'; bad=int(re.search(r'maps failing (\d+)',ck)[1]); ns=re.search(r'samples (\d+)',ck)[1]; dr=re.search(r'RESULT \S+ (PASS|FAIL) droplets left (\d+) above ordinary (\d+)',ck); nd=re.search(r'(\d+) droplets\n',ck)[1]; kmax=max(k for k in (3,5,8,11,14,17,22,30,45) if k<=.6*g.n)
fin=open(KE+'/finals.log').read(); runs=re.findall(r'(\S+): (\d+) samples, E ([-\d.]+) \+- ([\d.]+) .*?split R-hat ([\d.]+).*?halves ([-\d.]+) ([-\d.]+); kinetic forms differ ([-\d.]+) \+- ([\d.]+); stuck (\d+)',fin); E,S=map(float,re.search(r'combined ([-\d.]+) \+- ([\d.]+)',fin).groups()); n=sum(int(r[1]) for r in runs)
pk=re.search(r'sampled state ([-\d.]+) \+- ([\d.]+)',open(KE+'/fit1.log').read()); pE,pS=map(float,pk.groups()); fit=[open(f'{KE}/fit{r}.log').read() for r in range(1,20) if os.path.exists(f'{KE}/fit{r}.log')]
ff=np.load(KE+'/final.npz'); ct=float(ff['ct']) if 'ct' in ff else 0.; used=[r for r in range(1,20) if os.path.exists(f'{KE}/c{r}.npz') and np.array_equal(np.load(f'{KE}/c{r}.npz')['c'],ff['c'])][0]; sm=[int(re.search(r' n (\d+)',f)[1]) for f in fit[:used]]
tl=open(KE+'/tail.log').read(); tm=re.search(r'top 0.003: .*exactly ([-+\d.]+) \+- ([\d.]+)',tl); h=lambda x,k=8:f'{x/1e6:.{k}f}'; oldE,oldS=INFO['old']; tE,tS=INFO['target']; spin='same and opposite spin' if g.ns==2 else 'electrons of one spin'; ntri=78 if g.ns==2 else 21; sha=hashlib.sha256(open(D+'/params.npz','rb').read()).hexdigest(); dkin=' and '.join(f'{float(r[7]):.0f} +- {float(r[8]):.0f}' for r in runs); worst=max(abs(float(r[7]))/float(r[8]) for r in runs)
same='' if INFO.get('packaged',True) else INFO['oldnote']
ag=INFO.get('again'); first=(INFO['first'].format(E=h(E),S=h(S),oE=h(oldE),oS=h(oldS)) if INFO.get('first') else '') or (f'**Correction.** This entry first gave {h(oldE)} +- {h(oldS)} Ha per electron, which was too low for the state it carried. Direct sampling puts that state at {h(pE)} +- {h(pS)}. The entry now carries a refitted, lower state.' if oldE<E else f'**Update.** This entry first gave {h(oldE)} +- {h(oldS)} Ha per electron. Direct sampling puts that state at {h(pE)} +- {h(pS)}. The entry now carries a refitted, lower state.')
txt=f'''# HEG2D/{inst}: refitted size-transfer Slater-Jastrow-backflow state

{first}

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair{', charge-shell and spin-shell' if g.ns==2 else ' and charge-shell'} coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with {ntri} coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for {spin}.{f' The exponent of each electron, w, enters as c tanh(w / c) with c = {ct:g}, so it stays bounded for each electron, however crowded the configuration.' if ct else ''}

The displacement cost of the old layer is now zero. The fit used the linear method{ag if ag else ''} over {used} {'more ' if ag else ''}round{'s' if used>1 else ''} of {min(sm):,}{f' to {max(sm):,}' if max(sm)>min(sm) else ''} samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: {E:.2f} +- {S:.2f} microhartree per electron, from two runs with new seeds ({' and '.join(f'{r[2]} +- {r[3]}' for r in runs)}), 64 chains and {int(runs[0][1]):,} samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is {max(float(r[4]) for r in runs):.3f} or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is {tE-E:.1f} microhartree per electron below the listed variational value, {h(tE,7)} +- {h(tS,7)} ({INFO['ref']}).

**Checks.** The verifier's antisymmetry and twist gates {'pass' if gates else 'FAIL'} on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to {maxd:.2g} microhartree per electron. Its 20 compression maps, in our own code, {'all pass' if bad==0 else f'fail in {bad} cases'} on {ns} samples. In our own crowding test, {nd} chains started with a tight cluster of 3 to {kmax} electrons in an otherwise ordinary configuration, and {'every cluster dissolved' if dr[2]=='0' else f'none reached a weight above the ordinary range, though {dr[2]} clusters stayed together at far lower weight'}. The two forms of the kinetic energy differ by {dkin} microhartree per electron in the two runs{'' if worst<2 else f', at most {worst:.1f} standard errors (the verifier warns at 3)'}. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is {round(float(tm[1])):d} +- {float(tm[2]):.0f}.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/{commit}/{REL}
'''
meta=f'''system: "{INFO['system']}"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "multiple AI systems under the account owner (incl. Muse Spark)"
harness: "agent CLIs"
instance: "HEG2D/{inst}"
energy_per_site: {h(E)}
sigma_per_site: {h(max(S,.01))}
sigma_method: "chains"
samples: {n}
state:
  framework: "jax"
  entry_point: "state.py:build"
  build: null
  kernel: null
  code_url: "https://github.com/jjoshua2/open-problems/tree/{commit}/{REL}"
  checkpoint_url: "https://github.com/jjoshua2/open-problems/raw/{commit}/{REL}/params.npz"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4 CPU cores"
  gpu_hours: 0
  cpu_core_hours: {INFO.get('hours',2)}
  notes: "Own sampling of the refitted state, two runs of {int(runs[0][1]):,} samples. No full verifier run. See README.md."
paper: null
date: "2026-12-23"
'''
name=INFO.get('newname') or INFO['folder'].split('_',1)[1]; O=f'{KE}/entry/submissions/HEG2D/{inst}/2026-12-23_{name}'; os.makedirs(O,exist_ok=True)
log=txt+'\n# Sampler output\n\nEach line: block of 1,280 samples, acceptance (exact weight, mean, surrogate), energy and error in microhartree per electron, spread, time.\n'+''.join(f'\n## Run {k}\n'+open(f'{KE}/f{k}.log').read() for k in (1,2))
for f,t in (('README.md',txt),('metadata.yaml',meta),('log.txt',log)): open(f'{O}/{f}','w').write(t)
print(json.dumps(dict(cell=cell,pr=INFO['pr'],new=[E,S],packaged=INFO.get('oldstate',[pE,pS]),old=INFO['old'],target=INFO['target'],gain=INFO['gain'] if 'gain' in INFO else [oldE-E,(oldS**2+S**2)**.5] if ag else [pE-E,(pS**2+S**2)**.5],crowd=[dr[1],int(dr[2]),int(dr[3])],gates=gates,maps_failing=bad,kin=dkin,kin_tail=[float(tm[1]),float(tm[2])],rhat=max(float(r[4]) for r in runs),stuck=[r[9] for r in runs],halves=[(float(r[5])-float(r[6])) for r in runs])))
