"""refresh.py: re-read every entry from its pull request's current head; prints the ones whose energy or weights changed."""
import json,subprocess,re
R='/home/claude/open-problems';g=lambda *a:subprocess.run(['git','-C',R,*a],capture_output=True,text=True).stdout
exec(open('table.py').read().split('rows=[]')[0].replace("m=json.load(open('meta.json'))",''))
rows=json.load(open('rows.json'));ps=sorted({r['pr'] for r in rows})
U='https://github.com/quantum-many-body-leaderboard/open-problems'
subprocess.run(['git','-C',R,'fetch','-q',U]+[f'+refs/pull/{p}/head:refs/remotes/pr/{p}' for p in ps],check=True,timeout=100)
ch=[]
for r in rows:
    ref=f"pr/{r['pr']}";inst=r['instance'];fs=[x for x in g('ls-tree','-r','--name-only',ref,'submissions/'+inst).split('\n') if x.endswith('metadata.yaml') and 'jjoshua2' in x]
    if r['path'] in fs: p=r['path']
    elif fs: p=sorted(fs)[-1]
    else: print('gone',r['pr']);continue
    if len(fs)>1: print('several',r['pr'],fs)
    t=g('show',f'{ref}:{p}');d={k:f(t,k) for k in 'instance energy_per_site sigma_per_site samples framework entry_point build code_url checkpoint_url checkpoint_sha256 notes'.split()}
    if d['checkpoint_sha256']!=r['checkpoint_sha256'] or d['energy_per_site']!=r['energy_per_site']:
        ch.append(r['pr']);print('CHANGED',r['pr'],inst,r['energy_per_site'],'->',d['energy_per_site'],d['sigma_per_site'],'weights' if d['checkpoint_sha256']!=r['checkpoint_sha256'] else 'text only')
    r.update(d);r['path']=p
json.dump(rows,open('rows.json','w'),indent=1);print(ch)
