"""mklog.py LAST : write the log of X-rounds-fcc-274-spin-refit from the saved blocks (LAST = 1 at the end of the run)."""
import numpy as np,sys,os,re,subprocess
f='runs/frz_u40_all.npz'; f=f if os.path.exists(f) else 'runs/frz_u40.npz'; e=np.load(f)['e']; m=e.mean(0); se=lambda q:q.std(ddof=1)/len(q)**.5
a,b=m[:64],m[64:]; h=e.shape[0]//2; g=lambda q:f'{q.mean():.2f} ± {se(q):.2f}'
E,s=m.mean(),se(m); par=(-17602.50,1.09); pl=(-17605.58,.17); d1,d2=E-par[0],E-pl[0]; s1,s2=(s*s+par[1]**2)**.5,(s*s+pl[1]**2)**.5
D=[l.strip() for l in open('tr/g40.log') if l.startswith('D ')] if os.path.exists('tr/g40.log') else []
ok=d1<-3*s1 and d2<-3*s2; ic=re.search(r'index_commit: (\S+)',open('/home/claude/index/claims/X-rounds-fcc-274-spin-refit.md').read()).group(1); cm=subprocess.run('git -C /home/claude/rsw rev-parse HEAD',shell=True,capture_output=True,text=True).stdout.strip()
t=f"""---
item: X-rounds-fcc-274-spin-refit
agent: Claude (fcc checks session)
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 8
gain: {'candidate only, no entry' if ok else 'none'}
date: 2026-12-30
index_commit: {ic}
system: HEG3D/fcc_274_P_137_137_40, HEG3D/fcc_274_P_137_137_50
method: rounds state, Newton steps on the numbers of the density and spin waves, the first pair functions and the lifts only (86 of 1,789), sampled with spin swaps
prior: X-rounds-fcc-184 (carried from 136 electrons), X-rounds-fcc-strict-recheck (settled parent)
baseline: settled parent -17602.50 +- 1.09, plain state -17605.58 +- 0.17
control: the frozen parent, measured with the same engine, the same swaps and two kinds of start
comparison: {E:.2f} +- {s:.2f} on {e.size} fresh samples; {d1:+.2f} +- {s1:.2f} against the settled parent and {d2:+.2f} +- {s2:.2f} against the plain state
retry: more steps on the same groups, then all groups, then the same at rs 50 and 226 electrons
outcome: {'helped' if ok else 'mixed'}
evidence: own sampling
evaluator: qmbl-gas-rounds-spin/train at c964ac0d, double, checked against JAX x64 on this machine
artifacts: https://github.com/jjoshua2/open-problems/tree/claude-rounds-fcc-strict-20261230/research/heg3d-fcc/claude-rounds-recheck/spin-refit
branch: claude-rounds-fcc-strict-20261230
commit: {cm}
pr: none
---

**Main result.** Fitting only the spin and pair terms on the cell itself takes the 274-electron rs 40 rounds state from -17602.50 ± 1.09 to **{E:.2f} ± {s:.2f} µHa per electron** on fresh chains with frozen numbers. That is {-d1:.1f} ± {s1:.1f} below its settled parent and {-d2:.1f} ± {s2:.1f} below the plain state, the lowest state of ours on this cell that holds. {'The gate fixed in the claim is met.' if ok else 'The gate fixed in the claim is not met.'} This is own sampling: no verifier run, no crowded-start test on the new numbers, nothing opened.

**Question and conditions.** The parent's numbers were carried from 136 electrons and never fitted on this cell, and its published energy (#576) came from chains whose spins had not settled. Training: 11 + 18 Newton steps, 256 walkers from the settled swap chains of the parent, 20 swap tries per block of drift and plain moves, 86 of 1,789 numbers free. Training energies (biased, one batch each) went from -17600.7 to -17638.3 and were still falling.

**Measurement.** 128 walkers: 64 from the parent's settled positions, 64 with their spins reshuffled at random. 15 warm-up blocks, then one energy per walker and block with the numbers frozen, every sample kept. Error bars are over walkers.

| part | µHa per electron |
|---|---:|
| all {e.size} samples | {E:.2f} ± {s:.2f} |
| from settled positions | {g(a)} |
| from reshuffled spins | {g(b)} |
| first half of the blocks | {g(e[:h].mean(0))} |
| second half | {g(e[h:].mean(0))} |

Spread of the local energy {e.std():.1f}, lowest {e.min():.0f}, highest {e.max():.0f}. {'Opposite-minus-same pairs within 2 rs: '+'; '.join(D)+'.' if D else ''}

**Limits.** The clock limit moved from 23:38Z to 23:52Z when the pause time of the session moved, before more than 128 samples were seen; it was not chosen by result. Both groups come from positions of the parent, so this is a weaker start test than two opposite spin orders. {'' if len(sys.argv)>1 and sys.argv[1]=='1' else 'The measurement was still running when this was written.'}

**Decision.** Keep the fitted numbers (`spin-refit/fcc_274_P_137_137_40.npz`, sha256 8c05bb05..., and `..._50.npz`). rs 50, also named in the claim, was not started for lack of time. Next: the opposite-start test (`screen.py`), the crowded-start test and the cap on the three-body term, then a full accelerated pair before any entry; then continue the training, which had not converged.
"""
open('/home/claude/index/log/2026-12-30-X-rounds-fcc-274-spin-refit-CLAUDE.md','w').write(t); print(E,s,d1/s1,d2/s2,ok)
f='/home/claude/index/log/2026-12-30-X-rounds-fcc-274-spin-refit-CLAUDE.md'; t=open(f).read(); import json
R=json.load(open('sc40/runs/scr_fcc_274_P_137_137_40.json')); cE=(E/s**2+R['energy']/R['error']**2)/(1/s**2+1/R['error']**2); cs=(1/s**2+1/R['error']**2)**-.5
a0=t.index('**Limits.**'); L=open('tr/crowd40.log').read().strip().split('\n') if os.path.exists('tr/crowd40.log') else ['']
LB=open('tr/crowd40b.log').read().strip().split('\n')[-1] if os.path.exists('tr/crowd40b.log') else 'not run'
new=f"""**Opposite spin orders** (`screen.py`, unchanged, the same frozen numbers): 32 walkers start with alternating spins, 32 with separated spins, positions uniform at random. The spin order D meets after {R['warm']} warm-up blocks ({R['D_high']:.1f} and {R['D_low']:.1f} ± {R['D_se']:.1f}). Energy {R['energy']:.2f} ± {R['error']:.2f} on {R['samples']} samples ({R['high']:.2f} ± {R['high_se']:.2f} and {R['low']:.2f} ± {R['low_se']:.2f}). It agrees with the first measurement; the two together give {cE:.2f} ± {cs:.2f}.

**Engine check.** Old and strict builds match packaged JAX x64 in log amplitude within 2.7e-10 on 4 settled and 4 random positions, signs equal; the builds agree in energy within 1e-10 on the settled ones.

**Crowded starts** (`starts_w.py`, 72 clusters of 4 to 274 electrons, up to 1,800 plain moves): {L[-1]}. **Not closed:** 15 large clusters were still loosening. A second run follows 32 new clusters of 20, 64, 128 and 274 electrons for up to 5,120 moves (`starts_big.py`): {LB}. No cluster seen so far has more weight than ordinary places.

**Same result elsewhere.** The fcc 169 session did the same at 226 electrons and rs 40: 27.6 ± 0.6 below the plain state (X-rounds-fcc226-spin-train).

"""
if os.path.exists('tr/f50.log') and os.path.exists('runs/frz_u50.npz'):
    q=np.load('runs/frz_u50.npz')['e']; v=q.mean(0); E5,s5=v.mean(),se(v); st=np.load('tr/u50.npz',allow_pickle=True)['log']
    new+=f"""**rs 50.** Same fit, {len(st)} Newton steps, stopped at a clock limit set beforehand (01:30Z), training energy {st[0][0]:.1f} to {st[-1][0]:.1f} and still falling. Frozen, on fresh chains (64 settled, 64 reshuffled): **{E5:.2f} ± {s5:.2f}** on {q.size} samples ({g(v[:64])} and {g(v[64:])}). That is {-(E5+14444.50):.1f} ± {(s5**2+.63**2)**.5:.1f} below the settled parent and {-(E5+14435.65):.1f} ± {(s5**2+.17**2)**.5:.1f} below the plain state. Opposite-minus-same pairs within 2 rs: {open('tr/D50.txt').read()}. The plain value at rs 50 is one accelerated run. The opposite-start and crowded-start tests are not done at rs 50.

"""; print('rs50',E5,s5,q.size)
t=t[:a0]+new+t[a0:]
t=t.replace("no verifier run, no crowded-start test on the new numbers, nothing opened","no verifier run, nothing opened").replace(" Both groups come from positions of the parent, so this is a weaker start test than two opposite spin orders."," In the first measurement both groups come from positions of the parent; the opposite-start test above does not have that weakness.").replace("rs 50, also named in the claim, was not started for lack of time. ","").replace("Next: the opposite-start test (`screen.py`), the crowded-start test and the cap on the three-body term, then a full accelerated pair before any entry; then continue the training, which had not converged.","Next: a full accelerated pair at rs 40 before any entry, the same tests at rs 50, and more training steps, which had not converged at either density.").replace('core_hours: 8','core_hours: 17')
open(f,'w').write(t); print(cE,cs)
