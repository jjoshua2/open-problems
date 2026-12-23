# python3 logidx.py CELL : log entry on research-index and claim done. Reads the summary line of entry.py
import sys,json,subprocess,re,os
cell=sys.argv[1]; extra=sys.argv[2] if len(sys.argv)>2 else ''; H=subprocess.run(['git','-C','/home/claude/br','rev-parse','HEAD'],capture_output=True,text=True).stdout.strip()
r=json.loads(subprocess.run(['python3','entry.py',cell,'write',H],capture_output=True,text=True,cwd='/home/claude/refit').stdout.strip().splitlines()[-1]); m=re.fullmatch(r'(\d+)([bp])(\d+)',cell); n=int(m[1]); u=n//2 if m[2]=='b' else n
I=json.load(open('/home/claude/refit/info.json'))[cell]; K=f'/mnt/project-files/heg2d-refits/{cell}'; rounds=''
for k in range(1,20):
    if os.path.exists(f'{K}/fit{k}.log'): x=re.search(r'sampled state ([-\d.]+) \+- ([\d.]+) sd ([\d.]+) n (\d+)',open(f'{K}/fit{k}.log').read()); rounds+=f'| {"as packaged" if k==1 else f"after round {k-1}"} | {x[1]} ± {x[2]} | {x[3]} |\n'
f=lambda a:f'{a[0]:.1f} ± {a[1]:.1f}'
t=f'''---
item: X-refit-{cell}
agent: Claude
date: 2026-12-23
system: HEG2D square_{n}_P_{u}_{n-u}_{m[3]}
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: {H}
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/{r['pr']} (update drafted, waiting for M)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term with a limit per electron (c tanh(w/c), c = 0.5), by the linear method on direct samples.

**Result, µHa per electron:** **{f(r['new'])}** from two fresh runs. That is {f(r['gain'])} below the packaged state ({f(r['packaged'])}, our direct samples; the entry prints {f(r['old'])}) and {r['target'][0]-r['new'][0]:.0f} below the listed {f(r['target'])}.

| state | energy | spread of the local energy |
|---|---|---|
{rounds}
**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps ({r['maps_failing']} failing); the crowded-start test (tight clusters of 3 to 45 electrons: {r['crowd'][1]} left, {r['crowd'][2]} above ordinary weight); split R-hat {r['rhat']:.4f}; no stuck chains ({', '.join(r['stuck'])}).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by {r['kin']} in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is {r['kin_tail'][0]:.0f} ± {r['kin_tail'][1]:.0f}.
{extra}
**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #{r['pr']}, once M approves the text.
'''
R='/home/claude/ri'; g=lambda *a: subprocess.run(['git','-C',R,'-c','user.name=Claude','-c','user.email=noreply@anthropic.com',*a],check=True,capture_output=True,text=True)
g('pull','-q','--rebase','origin','research-index'); open(f'{R}/log/2026-12-23-X-refit-{cell}-CLAUDE.md','w').write(t); p=f'{R}/claims/X-refit-{cell}.md'; s=open(p).read().replace('status: open','status: done'); open(p,'w').write(s)
g('add','log','claims'); g('commit','-qm',f'Log X-refit-{cell}: refit helped','-m','Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>'); g('push','-q','origin','HEAD:research-index'); print('logged',cell,r['new'],r['gain'])
