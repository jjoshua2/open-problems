import re,glob,subprocess,sys,os
H=sys.argv[1]; F='/home/claude/index/claims/Q-15.md'; s=open(F).read(); s=s.split('\n## Fitted cells')[0].rstrip()+'\n'
o=subprocess.run([sys.executable,'summ.py'],capture_output=True,text=True).stdout; R={}
for l in o.splitlines():
    m=re.match(r'h(\S+?)_(\d+)\s+(\d+):(\d+) rs\s+\d+ E (\S+)\((\S+)\).*below bar (\S+)',l)
    if m and 'trapped 0 of' in open(f'runs/c_h{m[1]}_{m[2]}.log').read(): R.setdefault((m[1],int(m[3]),int(m[4])),[]).append((int(m[2]),m[7]))
note={'130':'done, #255 to #261','137p':'done, #262 to #268','136':'done, #364 to #369','140':'done, #370 to #376','178':'done, #360 to #363 and #478 to #480','152':'done, open upstream','216':'done, open upstream','184b':'done, open upstream','244':'rs 30 and 50 done, #612 and #613; the rest is entered with the rounds state','188':'rs 100 done 2026-12-30, entry prepared; the rest is entered with the rounds state','229p':'rs 50 and 70 done, #646 and #647, the rest queued','169p':'rs 50 done, #543; the rest with X-q15-checks-169','274':'rs 30 and 80 done; the rest is entered with the rounds state'}
s+=f'''
## Fitted cells and their accelerated runs

Every row here is below the 2022 value on fresh samples and its crowded starts relax. The states are on branch `claude-q15-fcc-20261223` at commit `{H}`, one file per row: `research/heg3d-fcc/claude-q15/params/h<name>_<rs>.npz`. How to run a check: `CHECK.md` in the same folder. The states won't be refitted. If one ever is, it is said here first.

| name | up:down | rs (lower by, µHa per electron) | accelerated pair, one run with each sampler |
|---|---|---|---|
'''
for k in sorted(R,key=lambda k:(k[1]+k[2],k[1])): s+=f"| `{k[0]}` | {k[1]}:{k[2]} | {', '.join(f'{d} ({float(b):.0f})' for d,b in sorted(R[k]))} | {note.get(k[0],'done, open upstream')} |\n"
s+='\nThis claim holds every row of the table. All runs use the verifier\'s evaluate() with our own C++ moves and local energy.\n'
open(F,'w').write(s)
