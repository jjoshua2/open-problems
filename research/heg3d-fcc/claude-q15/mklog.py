# rewrite the results table (and header lines) of the interim index log from the fresh-sample results
import subprocess,re,sys,glob,json
F='/home/claude/index/log/2026-12-24-Q-15-CLAUDE.md'; o=subprocess.run([sys.executable,'summ.py'],capture_output=True,text=True).stdout
R=[]
for l in o.splitlines():
    m=re.match(r'h(\S+?)_(\d+)\s+(\d+):(\d+) rs\s+\d+ E (\S+)\((\S+)\) bar (\S+)\(\S+\) DMC \S+ below bar (\S+) share of gap (\S+)',l)
    if m and 'trapped 0 of' in (open(f'runs/c_h{m[1]}_{m[2]}.log').read() if glob.glob(f'runs/c_h{m[1]}_{m[2]}.log') else ''): R.append((int(m[3])+int(m[4]),int(m[3]),int(m[4]),int(m[2]),m[5],m[6],m[7],m[8],m[9],m[1]))
R.sort(); H='/mnt/project-files/heg3d-fcc-checks/runs'
def nm(r): return f"{r[0]}"+('' if r[1]==r[2] else ' polarized' if r[2]==0 else f' ({r[1]}:{r[2]})')
def full(r):
    q=[json.load(open(f)) for f in glob.glob(f'runs/v_{r[9]}_{r[3]}_s?.json')]
    return 'two runs' if r[9] in ('130','137p','140') or (r[9]=='178' and r[3] in (60,70,80,100)) or len(q)==2 else 'one run' if q else ''
T='| electrons | rs | ours | 2022 value | lower by | share of the gap to their diffusion value | accelerated pair |\n|---:|---:|---:|---:|---:|---:|---|\n'+''.join(f"| {nm(r)} | {r[3]} | {float(r[4]):.1f} ± {float(r[5]):.1f} | {float(r[6]):.1f} | {float(r[7]):.0f} | {r[8]} | {full(r)} |\n" for r in R)
s=open(F).read(); s=re.sub(r'\| electrons \| rs \|.*?\n(?=\n)',lambda m:T,s,count=1,flags=re.S); open(F,'w').write(s); print(len(R))
