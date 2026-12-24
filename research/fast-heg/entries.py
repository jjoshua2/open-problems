import subprocess,re,json
def g(*a): return subprocess.run(['git',*a],capture_output=True,text=True).stdout
import collections
try: import yaml
except ImportError: yaml=None
rows=[]
for l in open('/tmp/prfiles.txt'):
    n,f=l.split(' ',1); f=f.strip()
    if f.endswith('metadata.yaml'):
        rows.append((int(n),f))
out=[]
for n,f in rows:
    t=g('show',f'pr/{n}:{f}')
    out.append(dict(pr=n,path=f,meta=t))
json.dump(out,open('/home/claude/q04/meta.json','w'))
print(len(out))
