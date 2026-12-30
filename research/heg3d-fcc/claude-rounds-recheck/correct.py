"""correct.py PR... : corrected submission folders for rounds rows whose published energy came from chains that had not settled. Same weights, new energy, text and log. Nothing is published."""
import sys,json,re,glob,subprocess,os,datetime
G='/home/claude/open-problems'; g=lambda *a:subprocess.run(['git','-C',G,*a],capture_output=True,text=True,check=True).stdout
CODE='52dfefb86c87ecd9e42cfc7b25d0b572849fdaee'
def result(n,rs,cell):
    f=f'runs/scr_{cell}.json'
    if n==274:
        import numpy as np
        z=np.load(f'runs/swap_{rs}.ck.npz'); e,d=z['e'],z['d'][41:]; m=e.mean(0); se=lambda q:q.std(ddof=1)/len(q)**.5; h=64
        return dict(energy=m.mean(),error=se(m),high=m[:h].mean(),high_se=se(m[:h]),low=m[h:].mean(),low_se=se(m[h:]),D_high=d.mean(0)[:h].mean(),D_low=d.mean(0)[h:].mean(),D_se=se(d.mean(0)[h:]),warm=40,samples=e.size,walkers=128,seed=json.load(open('seeds.json'))[str(rs)],tries=20,plain=10,a='stored positions of the plain state',b='random positions')
    r=json.load(open(f)); r.update(walkers=64,tries=40,plain=5,a='spins that alternate as much as possible',b='all up electrons on one side of the cell'); return r
for pr in map(int,sys.argv[1:]):
    fs=[f for f in g('diff','--name-only',f'refs/up/main...refs/up/{pr}').split() if f.startswith('submissions/')]; d=os.path.dirname(fs[0]); cell=d.split('/')[2]; n,rs=int(cell.split('_')[1]),int(cell.split('_')[-1]); R=result(n,rs,cell)
    rd,md=[g('show',f'refs/up/{pr}:{d}/{x}') for x in ('README.md','metadata.yaml')]; today='2026-12-30'; o=f"out/{d.replace(d.split('/')[3][:10],today)}-settled"; os.makedirs(o,exist_ok=True)
    old=float(re.search(r'^energy_per_site: (\S+)',md,re.M)[1])*1e6; oldse=float(re.search(r'^sigma_per_site: (\S+)',md,re.M)[1])*1e6; lst=float(re.search(r'listed variational value is (-[\d.]+)',rd)[1]); E,s=R['energy'],R['error']; pl=re.search(r'has (-[\d.]+) ± ([\d.]+)',rd); L=lst-E; P=float(pl[1])-E if pl else None
    md=re.sub(r'^energy_per_site: .*',f'energy_per_site: {E/1e6:.8f}',md,flags=re.M); md=re.sub(r'^sigma_per_site: .*',f'sigma_per_site: {s/1e6:.8f}',md,flags=re.M); md=re.sub(r'^samples: .*',f"samples: {R['samples']}",md,flags=re.M); md=re.sub(r'^date: .*',f'date: "{today}"',md,flags=re.M); md=re.sub(r'cpu_core_hours: .*','cpu_core_hours: 8',md)
    a=rd.index('Energy -'); b=rd.index('**State.**'); c=rd.index('## Measurement'); k=rd.index('## Checks')
    head=f"Energy {E:.1f} ± {s:.1f}, from our own sampling, not from the verifier. **This corrects [#{pr}](https://github.com/quantum-many-body-leaderboard/open-problems/pull/{pr}), which gave {old:.1f} ± {oldse:.1f} for the same state, {E-old:.1f} too low.** The listed variational value is {lst:.1f} (Azadi and Drummond 2022), so this is {L:.0f} lower."
    if P is not None: head+=f" Our plain Slater-Jastrow-backflow state on this cell has {pl[1]} ± {pl[2]} (our own sampling), "+(f'which is {P:.1f} higher.' if P>0 else f'which is {-P:.1f} lower than this state.')
    meas=f"""## Measurement

**Why the first number was wrong.** Those chains started from positions of our plain state and ran 260 moves. The local spin order of this state changes much more slowly than that. At the end of that run the spin order was still far from the level where it settles (table below).

**What we did now.** {R['walkers']} chains, half started from {R['a']} and half from {R['b']}. A block is 10 all-electron moves with drift, {R['plain']} without, and {R['tries']} tries to exchange a random up electron with a random down electron, accepted on the change of |psi|^2. The proposal is symmetric, so the sampled density stays exact. After {R['warm']} blocks of warm-up, `energy_per_site` averages {R['samples']:,} samples. The error is from the spread of the chain means. All samples of this run count, and none is clipped.

| start | energy | opposite minus same spin pairs within 2 rs |
|---|---:|---:|
| {R['a']} | {R['high']:.1f} ± {R['high_se']:.1f} | {R['D_high']:.0f} |
| {R['b']} | {R['low']:.1f} ± {R['low_se']:.1f} | {R['D_low']:.0f} ± {R['D_se']:.0f} |

The compiled engine agrees with the JAX state on this machine (log psi within 2e-8 on fixed positions). Code, energies and log: [claude-rounds-recheck](https://github.com/jjoshua2/open-problems/tree/{CODE}/research/heg3d-fcc/claude-rounds-recheck).

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. Its sampler has no spin exchanges, so a short run started from ordinary positions can land below this number.

"""
    open(o+'/README.md','w').write(rd[:a]+head+'\n\n'+rd[b:c]+meas+rd[k:]); open(o+'/metadata.yaml','w').write(md)
    lines=[l for l in (open('sa.log').read() if rs==40 else open('sb.log').read()).splitlines() if f'rs {rs} ' in l] if n==274 else [l for l in open('scr.log').read().splitlines() if cell in l]
    open(o+'/log.txt','w').write(f'Settled measurement of {cell}, microhartree per electron, seed {R["seed"]}\n'+'\n'.join(dict.fromkeys(lines))+'\n'); print(pr,cell,'%.2f +- %.2f'%(E,s),'was',old,'| below listed %.0f'%L,'| below plain',None if P is None else round(P,1),o)
