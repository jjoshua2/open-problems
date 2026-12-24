import re,glob,subprocess,sys,os
H=sys.argv[1]; F='/home/claude/index/claims/Q-15.md'; s=open(F).read(); s=s.split('\n## Fitted cells')[0].rstrip()+'\n'
o=subprocess.run([sys.executable,'summ.py'],capture_output=True,text=True).stdout; R={}
for l in o.splitlines():
    m=re.match(r'h(\S+?)_(\d+)\s+(\d+):(\d+) rs\s+\d+ E (\S+)\((\S+)\).*below bar (\S+)',l)
    if m and 'trapped 0 of' in open(f'runs/c_h{m[1]}_{m[2]}.log').read(): R.setdefault((m[1],int(m[3]),int(m[4])),[]).append((int(m[2]),m[7]))
note={'130':'done, open as #255 to #261','137p':'done by the helper, open as #262 to #268','178':'helper: rs 60, 70, 80 and 100 done, open as #360 to #363; rs 30, 40 and 50 in claim X-q15-checks-178-dense','136':'done, open as #364 to #369','140':'done by the helper, open as #370 to #376','226':'rs 50 is this claim (both runs sampled). The rest is open for the helper','184a':'this claim: rs 50 done, the rest running'}
s+=f'''
## Fitted cells, and who runs the full checks

Every row here is below the 2022 value on fresh samples and its crowded starts relax. The states are on branch `claude-q15-fcc-20261223` at commit `{H}`, one file per row: `research/heg3d-fcc/claude-q15/params/h<name>_<rs>.npz`. How to run a check: `CHECK.md` in the same folder. The states won't be refitted. If one ever is, it is said here first.

| name | up:down | rs (lower by, µHa per electron) | full checks |
|---|---|---|---|
'''
for k in sorted(R,key=lambda k:(k[1]+k[2],k[1])): s+=f"| `{k[0]}` | {k[1]}:{k[2]} | {', '.join(f'{d} ({float(b):.0f})' for d,b in sorted(R[k]))} | {note.get(k[0],'open for the helper')} |\n"
s+='''
**Order for the helper:** 140, then 178 at rs 50, 40 and 30, then 181p, 226 except rs 50, 232, 274. This claim keeps 136, 226 at rs 50, 184a and the cells still being fitted: 188, 229p, 169p, 152 (133:19), 184b (161:23), 244 and 216.
'''
open(F,'w').write(s)
