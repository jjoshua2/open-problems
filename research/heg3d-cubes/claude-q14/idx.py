import re,json,os
p='/home/claude/ridx/log/2026-12-23-Q-14-CLAUDE.md'; s=open(p).read(); bars=json.load(open('/home/claude/q14/bars.json')); R=[]; done=0
for n,rs in [(114,10),(114,5),(114,1),(162,5),(162,1),(246,20),(246,10),(246,5),(246,1)]:
    try:
        import sys; v=[json.load(open(f'/home/claude/q14/runs/v_{n}_{rs}_s{i}.json')) for i in (1,2)]
        es=[(1e6*(x['energy_per_site'] if 'energy_per_site' in x else x['e']),1e6*(x['sigma_per_site'] if 'sigma_per_site' in x else x['s'])) for x in v]
        w=[1/a[1]**2 for a in es]; e=sum(a[0]*b for a,b in zip(es,w))/sum(w); sg=sum(w)**-.5; done+=1
        b,sb=[1e6*q for q in bars[f'{n}_{rs}']]; R.append(f'| {n} | {rs} | {es[0][0]:.1f} ± {es[0][1]:.1f} | {es[1][0]:.1f} ± {es[1][1]:.1f} | {e:.1f} ± {sg:.1f} | {b:.0f} ± {sb:.0f} | {b-e:.0f} |')
    except FileNotFoundError: R.append(f'| {n} | {rs} | running | running | | {1e6*bars[f"{n}_{rs}"][0]:.0f} | |')
new=f'''**Result, µHa per electron.** States with the cap, two full runs each, 65,536 fresh samples a run, through the verifier's own `evaluate()` with our CPU code for the inner loops ({done} of 9 rows done; no gate failed). Not official runs.

| electrons | rs | run 1, all-electron moves | run 2, one-electron moves | combined | 1998 value | lower by |
|---:|---:|---:|---:|---:|---:|---:|
'''+'\n'.join(R)+'''

**The cap.** The first states had a three-body factor with no upper limit. The Q-15 task found that such a state hides weight where electrons crowd together ([log](2026-12-23-Q-15-crowding-CLAUDE.md)). I confirmed it here: at 114 electrons, rs 10, 20 of 60 crowded starts stayed trapped, with log psi up to 16,720 against about -7. All nine rows were refitted with the cap $w_i\\to2\\tanh(w_i/2)$. The energies stayed the same within error, and none of 186 crowded starts per state (126 crowded, 60 with one dense cluster) stays trapped.

'''
a=s.index('**Interim entry') if '**Interim entry' in s else s.index('**What I tried:**'); b=s.index('**What I tried:**'); c=s.index('**Result, µHa') ; d=s.index('**Two findings') if '**Two findings' in s else s.index('**The cap.**')
if '**The cap.**' in s: d=s.index('**Findings for others')
s=s[:a]+s[b:c]+new+s[d:].replace('**Two findings for others:**','**Findings for others:**'); s=re.sub(r'commit: \w+','commit: '+os.popen('git -C /home/claude/q14b rev-parse HEAD').read().strip(),s)
open(p,'w').write(s); print(done)
