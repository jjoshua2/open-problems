"""post.py: copy finished pairs into research-index (data/, claims/, one combined log)."""
import json,os,re,glob,shutil,subprocess
RI='/home/claude/research-index';os.chdir('/home/claude/q04')
R={r['pr']:r for r in json.load(open('rows.json'))};rep=json.load(open('report.json'))
cl={}
for f in glob.glob(RI+'/claims/Q-04-*.md'):
    m=re.search(r'upstream PR #(\d+)',open(f).read())
    if m: cl[int(m[1])]=os.path.basename(f)[:-3]
num=lambda x,k=2:f'{x:.{k}f}'
def key(r): d,s=r['inst'].split('/');q=s.split('_');return d,q[0],int(q[1]),int(q[4] if d=='HEG3D' else q[3])==0,float(q[-1])
ev={}
for l in open(RI+'/RESULTS.md'):
    c=[x.strip() for x in l.split('|')]
    m=re.search(r'\[#(\d+)\]',l)
    if m and len(c)>7: ev[int(m[1])]=c[6]
rep.sort(key=key);rows=[];bad=[]
for r in rep:
    p=r['pr'];c=cl.get(p)
    if c is None: print('no claim',p);continue
    D=f'{RI}/data/{c}';os.makedirs(D,exist_ok=True);shutil.copy(f'out/{p}/entry.json',D)
    E=json.load(open(f'out/{p}/entry.json'))
    for l in list(open('seeds.txt'))+[l for l in open('extra.txt') if os.path.exists('out/%s/k_%s.json'%tuple(l.split()[:2]))]:
        a,s=l.split()[:2]
        if int(a)==p: shutil.copy(f'out/{p}/k_{s}.json',f'{D}/score_{s}.json')
    ok=r['verified']; big=abs(r['z'])>3
    if not ok or r['z']>3: bad.append(r)
    mg=(r['bar']-r['E'],(r['s']**2+r['sb']**2)**.5) if r['bar'] else None
    q=r['inst'].split('/')[1].split('_');d='3D '+q[0] if 'HEG3D' in r['inst'] else '2D'
    sp=q[2:-1];pol=sp[-1]=='0' if len(sp)>=3 else False
    rows.append(f"| [#{p}](https://github.com/quantum-many-body-leaderboard/open-problems/pull/{p}) | {d} {q[1]}{' polarized' if pol else ''}, rs {q[-1]} | {num(r['claimed'])} ± {num(r['sc'])} | {ev.get(p,'not listed')} | **{num(r['E'])} ± {num(r['s'])}** | {r['z']:+.1f} | {r['agree']:.1f} | {r['rhat']:.4f} | "+(f"{num(mg[0],1)} ± {num(mg[1],1)}" if mg else 'no value')+f" | {'yes' if ok else 'NO'} |")
    f=f'{RI}/claims/{c}.md';t=open(f).read()
    if r.get('npend'): t2=re.sub(r'status: \w+','status: open',t,count=1).split('\n\n**Outcome:**')[0].rstrip()+'\n';open(f,'w').write(t2);t='status: done'
    if 'status: done' not in t:
        t=re.sub(r'status: \w+','status: done',t,1)
        t=t.rstrip()+f"\n\n**Outcome:** {'Passes' if ok else 'DOES NOT PASS'} at the full budget with two fresh seeds: {num(r['E'])} ± {num(r['s'])} µHa/e against {num(r['claimed'])} ± {num(r['sc'])} in the entry ({r['z']:+.1f} sigma). Log: log/2026-12-23-Q-04-full-checks-Claude.md.\n"
        open(f,'w').write(t)
H=open('log_head.md').read().replace('@N@',str(len(rows))).replace('@P@',str(sum(r['verified'] for r in rep)))
T="| Entry | System | Stated in the entry | Evidence before | Two full runs, combined | Shift (sigma) | Seeds differ by (sigma) | Largest R-hat | Below the listed value by | Passes |\n|---|---|---|---|---|---|---|---|---|---|\n"+'\n'.join(rows)
w=[r for r in rep if r['warn']];SC=json.load(open('second.json')) if os.path.exists('second.json') else {}
CE='; '.join('#%d'%r['pr']+(f" (second sampler run: {SC[str(r['pr'])]['E']:.2f} ± {SC[str(r['pr'])]['s']:.2f}, {SC[str(r['pr'])]['agree']:.1f} sigma from the first, "+('claim_ready is true' if SC[str(r['pr'])]['claim_ready'] else 'NOT claim ready')+')' if str(r['pr']) in SC else ' (second sampler not run yet)') for r in rep if r['verified'] and not r['claim_ready']) or 'none';SH=', '.join('#%d'%r['pr'] for r in rep if 'convergence check failed' in ev.get(r['pr'],'') and r['verified']) or 'none';W='; '.join(f"#{r['pr']} ({', '.join(r['warn'])})" for r in w) or 'none'
for r in bad:
    e=[(x,json.load(open(f"out/{r['pr']}/entry.json"))) for x in []]
def ext(r):
    if not r['ex'] and not r['npend']: return ''
    import math
    v=[(a,r['s']*2**.5) for a in r['e']]+[(a,b) for a,b,_ in r['ex']];w=[1/b**2 for _,b in v];m=sum(a*c for (a,_),c in zip(v,w))/sum(w);c2=sum(((a-m)/b)**2 for a,b in v)
    return f" Seeds: {', '.join(f'{a:.2f}' for a,_ in v)} (each ± {v[0][1]:.2f}); all {len(v)} together {m:.2f} ± {sum(w)**-.5:.2f}, chi squared {c2:.1f} for {len(v)-1} degrees of freedom."+(f" {r['npend']} more fresh seeds are running." if r['npend'] else '')
B='None so far.' if not bad else '\n  - '.join(['']+[f"#{r['pr']}: shift {r['z']:+.1f} sigma, failed gates {r['bad']}, {'; '.join(r['problems'])}."+ext(r)+json.load(open('notes.json')).get(str(r['pr']),'') for r in bad])
open(RI+'/log/2026-12-23-Q-04-full-checks-Claude.md','w').write(H.replace('@T@',T).replace('@W@',W).replace('@B@',B).replace('@S@',SH).replace('@C@',CE))
print(len(rows),'rows; bad:',B)
